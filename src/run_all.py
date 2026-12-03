"""Full analysis run following docs/protocol.md.

  python -m src.run_all                 # whole collection
  python -m src.run_all --pilot         # pilot patients only (outputs prefixed pilot_)

Steps: scan every SEG for labeled voxels -> per patient, try mask-positive studies in
protocol order until one can be placed on its PET grid -> QC -> region counts.
Per-patient results are cached in data/cache/ so an interrupted run resumes.
"""
from __future__ import annotations

import argparse
import json
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
from tqdm import tqdm

from src import config
from src.cohort import candidate_order
from src.download import download
from src.pipeline import process_study, seg_file, seg_labeled_voxels, study_dir, try_rebuild

CACHE = config.DATA_DIR / "cache"
SEG_SCAN = config.RESULTS_DIR / "seg_scan.csv"
QC_COLS = ["qc1_geometry", "qc2_voxels_eq_frame_sum", "qc3_slices_eq_frames", "qc4_highdicom_match"]


def _scan_one(patient, study):
    try:
        return {"PatientID": patient, "StudyInstanceUID": study, **seg_labeled_voxels(seg_file(patient, study))}
    except Exception as e:
        return {"PatientID": patient, "StudyInstanceUID": study, "scan_error": repr(e)}


def scan_segs(table: pd.DataFrame, workers: int) -> pd.DataFrame:
    old = pd.read_csv(SEG_SCAN) if SEG_SCAN.exists() else pd.DataFrame(columns=["StudyInstanceUID"])
    if "scan_error" in old:
        old = old[old.scan_error.isna()]
    todo = table[~table.StudyInstanceUID.isin(old.StudyInstanceUID)]
    rows = []
    if len(todo):
        with ProcessPoolExecutor(workers) as ex:
            futs = [ex.submit(_scan_one, r.PatientID, r.StudyInstanceUID) for r in todo.itertuples()]
            for f in tqdm(as_completed(futs), total=len(futs), desc="scan SEGs"):
                rows.append(f.result())
    scan = pd.concat([old, pd.DataFrame(rows)], ignore_index=True)
    scan.to_csv(SEG_SCAN, index=False)
    return scan[scan.StudyInstanceUID.isin(table.StudyInstanceUID)]


def patient_job(patient: str, candidates: list[str], with_pet: bool) -> dict:
    cache = CACHE / f"{patient}.json"
    if cache.exists():
        return json.loads(cache.read_text())
    events, record, selected = [], None, None
    for study in candidates:
        try:
            rebuilt = try_rebuild(patient, study)
        except ValueError as e:
            events.append(dict(level="study", PatientID=patient, StudyInstanceUID=study,
                               stage="not_placeable", reason=str(e)))
            continue
        except Exception as e:
            events.append(dict(level="study", PatientID=patient, StudyInstanceUID=study,
                               stage="processing_error", reason=f"{type(e).__name__}: {e}"))
            continue
        selected = study
        try:
            record = process_study(patient, study, with_pet=with_pet, rebuilt=rebuilt)
        except Exception as e:
            events.append(dict(level="patient", PatientID=patient, StudyInstanceUID=study,
                               stage="processing_error", reason=traceback.format_exc(limit=2)))
        break
    if selected is None:
        events.append(dict(level="patient", PatientID=patient, StudyInstanceUID="",
                           stage="no_placeable_study", reason=f"{len(candidates)} mask-positive studies, none placeable"))
    elif record is not None and not record["qc_pass"]:
        failed = [c for c in QC_COLS if not record[c]]
        events.append(dict(level="patient", PatientID=patient, StudyInstanceUID=selected,
                           stage="qc_fail", reason=";".join(failed)))
    out = {"PatientID": patient, "selected": selected, "n_candidates": len(candidates),
           "rank_selected": candidates.index(selected) + 1 if selected else None,
           "record": record, "events": events}
    CACHE.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(out, default=_json_default))
    return out


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return str(o)


def run(patients=None, prefix="", workers=4, with_pet=True):
    config.RESULTS_DIR.mkdir(exist_ok=True)
    table = pd.read_csv(config.STUDY_TABLE)
    if patients is not None:
        table = table[table.PatientID.isin(patients)]

    scan = scan_segs(table, workers)
    if "scan_error" in scan and scan.scan_error.notna().any():
        raise SystemExit(f"SEG scan failed for {scan.scan_error.notna().sum()} studies; see {SEG_SCAN}")
    vox = scan.set_index("StudyInstanceUID").labeled_voxels
    t = table.assign(labeled_voxels=table.StudyInstanceUID.map(vox))

    # PET needed for every mask-positive study (e.g. a NEGATIVE-labelled study with voxels)
    pos = t[t.labeled_voxels > 0]
    need = pos[[not (study_dir(r.PatientID, r.StudyInstanceUID) / "PT").is_dir() for r in pos.itertuples()]]
    if len(need):
        print(f"Downloading PET for {len(need)} mask-positive studies not yet on disk")
        download(need, modalities=["PT"])

    events = [dict(level="study", PatientID=r.PatientID, StudyInstanceUID=r.StudyInstanceUID,
                   stage="mask_empty", reason=f"0 labeled voxels (diagnosis {r.diagnosis})")
              for r in t[t.labeled_voxels == 0].itertuples()]
    jobs = {}
    for pid, g in t.groupby("PatientID"):
        c = candidate_order(g, vox)
        if c:
            jobs[pid] = c
        else:
            events.append(dict(level="patient", PatientID=pid, StudyInstanceUID="", stage="no_mask_positive_study",
                               reason=f"{len(g)} studies, all masks empty"))

    results = []
    with ProcessPoolExecutor(workers) as ex:
        futs = {ex.submit(patient_job, p, c, with_pet): p for p, c in jobs.items()}
        for f in tqdm(as_completed(futs), total=len(futs), desc="patients"):
            results.append(f.result())

    for r in results:
        events += r["events"]
    ev = pd.DataFrame(events, columns=["level", "PatientID", "StudyInstanceUID", "stage", "reason"])
    sel = pd.DataFrame([{k: r[k] for k in ("PatientID", "selected", "n_candidates", "rank_selected")} for r in results])
    recs = pd.DataFrame([r["record"] for r in results if r["record"] is not None])

    meta = t.set_index("StudyInstanceUID")[["StudyDate", "diagnosis", "PatientAge", "PatientSex"]]
    if len(recs):
        recs = recs.join(meta, on="StudyInstanceUID")
        recs["age_years"] = pd.to_numeric(recs.PatientAge.astype(str).str.rstrip("Y"), errors="coerce")
    qc = recs[["PatientID", "StudyInstanceUID", *QC_COLS, "qc_pass", "uptake_ratio", "uptake_flag",
               "flip_rows", "flip_cols", "match_methods", "warnings"]] if len(recs) else pd.DataFrame()
    included = recs[recs.qc_pass] if len(recs) else recs

    ev.to_csv(config.RESULTS_DIR / f"{prefix}exclusions.csv", index=False)
    sel.to_csv(config.RESULTS_DIR / f"{prefix}cohort_selection.csv", index=False)
    qc.to_csv(config.RESULTS_DIR / f"{prefix}qc_checks.csv", index=False)
    counts_name = "pilot_counts.csv" if prefix == "pilot_" else "patient_counts.csv"
    included.to_csv(config.RESULTS_DIR / counts_name, index=False)

    # Flow diagram numbers
    flow = [
        ("Studies in collection", len(t)),
        ("Patients in collection", t.PatientID.nunique()),
        ("Studies with empty mask", int((t.labeled_voxels == 0).sum())),
        ("Mask-positive studies", len(pos)),
        ("Patients with >=1 mask-positive study", len(jobs)),
        ("Mask-positive studies not placeable on PET grid", int((ev.stage == "not_placeable").sum())),
        ("Patients with no placeable study", int((ev.stage == "no_placeable_study").sum())),
        ("Patients with a selected study", int(sel.selected.notna().sum())),
        ("Patients with processing error", int(((ev.stage == "processing_error") & (ev.level == "patient")).sum())),
        ("Patients excluded at QC", int((ev.stage == "qc_fail").sum())),
        ("Patients analysed", len(included)),
    ]
    pd.DataFrame(flow, columns=["step", "n"]).to_csv(config.RESULTS_DIR / f"{prefix}flow.csv", index=False)

    # Protocol checks (must hold for every analysed patient)
    if len(included):
        bad = included[~(included.check_pre6_ge_pre26 & included.check_total_vol_equal)]
        if len(bad):
            print(f"!! PROTOCOL CHECK FAILED for {len(bad)} patients: {bad.PatientID.tolist()}")
        else:
            print(f"Protocol checks OK for all {len(included)} analysed patients "
                  "(pre-filter 6 >= 26; total volume identical).")
        n_flag = int(included.uptake_flag.fillna(False).sum())
        print(f"Uptake screen flags for visual review: {n_flag}")
    for step, n in flow:
        print(f"  {step:52s} {n}")
    return included, ev, flow


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--no-pet", action="store_true", help="skip PET pixel loading (no uptake screen / SimpleITK check)")
    a = ap.parse_args()
    if a.pilot:
        run(pd.read_csv(config.PILOT_PATIENTS).PatientID.tolist(), "pilot_", a.workers, not a.no_pet)
    else:
        run(None, "", a.workers, not a.no_pet)


if __name__ == "__main__":
    main()
