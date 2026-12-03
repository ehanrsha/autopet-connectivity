"""Download SEG and/or PET series from NCI Imaging Data Commons.

Files land in data/idc/<PatientID>/<StudyInstanceUID>/<Modality>/.
Already-downloaded series are skipped, so an interrupted run can simply be re-run.

Examples:
  python -m src.download --pilot --dry-run          # size estimate for the pilot
  python -m src.download --pilot                    # download the pilot
  python -m src.download --patients PETCT_0011f3deaf PETCT_0123456789
  python -m src.download --positive --modalities SEG   # all positive-diagnosis SEGs (~3.6 GB)
"""
from __future__ import annotations

import argparse
import datetime as dt
from pathlib import Path

import pandas as pd
from idc_index import IDCClient

from src import config

MOD_COL = {"SEG": "SEG_SeriesInstanceUID", "PT": "PT_SeriesInstanceUID"}
SIZE_COL = {"SEG": "SEG_size_MB", "PT": "PT_size_MB"}
DIR_TEMPLATE = "%PatientID/%StudyInstanceUID/%Modality"
FAIL_LOG = config.RESULTS_DIR / "download_failures.csv"


def series_dir(patient: str, study: str, modality: str) -> Path:
    return config.IDC_DIR / patient / study / modality


def is_complete(path: Path, expected_files: int) -> bool:
    return path.is_dir() and len(list(path.glob("*.dcm"))) >= expected_files


def select(table: pd.DataFrame, patients=None, studies=None) -> pd.DataFrame:
    sel = table
    if patients is not None:
        sel = sel[sel.PatientID.isin(patients)]
    if studies is not None:
        sel = sel[sel.StudyInstanceUID.isin(studies)]
    return sel


def download(table: pd.DataFrame, modalities=("SEG", "PT"), dry_run=False) -> pd.DataFrame:
    """Download the given studies' series. Returns a per-series status frame."""
    client = IDCClient()
    rows = []
    for r in table.itertuples():
        for mod in modalities:
            uid = getattr(r, MOD_COL[mod])
            if not isinstance(uid, str):
                continue
            expected = 1 if mod == "SEG" else int(r.PT_n_slices)
            rows.append(
                dict(PatientID=r.PatientID, StudyInstanceUID=r.StudyInstanceUID, Modality=mod,
                     SeriesInstanceUID=uid, size_MB=getattr(r, SIZE_COL[mod]),
                     done=is_complete(series_dir(r.PatientID, r.StudyInstanceUID, mod), expected))
            )
    plan = pd.DataFrame(rows)
    todo = plan[~plan.done]
    print(f"{len(plan)} series selected, {plan.done.sum()} already on disk, "
          f"{len(todo)} to download ({todo.size_MB.sum() / 1024:.2f} GB).")
    if dry_run or todo.empty:
        return plan

    config.IDC_DIR.mkdir(parents=True, exist_ok=True)
    failures = []
    # Batch by modality; idc-index handles parallelism internally via s5cmd.
    for mod, grp in todo.groupby("Modality"):
        uids = grp.SeriesInstanceUID.tolist()
        for i in range(0, len(uids), 50):
            chunk = uids[i : i + 50]
            try:
                client.download_from_selection(
                    downloadDir=str(config.IDC_DIR), seriesInstanceUID=chunk,
                    dirTemplate=DIR_TEMPLATE, use_s5cmd_sync=True, show_progress_bar=True,
                )
            except Exception as e:  # log and keep going
                failures += [dict(SeriesInstanceUID=u, Modality=mod, error=repr(e)) for u in chunk]

    # Verify on disk
    for r in plan.itertuples():
        exp = 1 if r.Modality == "SEG" else None
        d = series_dir(r.PatientID, r.StudyInstanceUID, r.Modality)
        n = len(list(d.glob("*.dcm"))) if d.is_dir() else 0
        if n == 0 or (exp and n < exp):
            failures.append(dict(SeriesInstanceUID=r.SeriesInstanceUID, Modality=r.Modality,
                                 error=f"missing after download ({n} files)"))
    if failures:
        f = pd.DataFrame(failures).drop_duplicates("SeriesInstanceUID")
        f["time"] = dt.datetime.now().isoformat(timespec="seconds")
        f.to_csv(FAIL_LOG, mode="a", header=not FAIL_LOG.exists(), index=False)
        print(f"{len(f)} series failed; see {FAIL_LOG}")
    else:
        print("All selected series present on disk.")
    return plan


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--patients", nargs="+", help="PatientIDs (all their studies)")
    g.add_argument("--pilot", action="store_true", help="patients in results/pilot_patients.csv")
    g.add_argument("--positive", action="store_true", help="all studies with a non-NEGATIVE diagnosis")
    g.add_argument("--all", action="store_true", help="every study in the collection")
    g.add_argument("--studies-file", help="CSV with a StudyInstanceUID column")
    ap.add_argument("--modalities", nargs="+", default=["SEG", "PT"], choices=["SEG", "PT"])
    ap.add_argument("--dry-run", action="store_true", help="only print the size estimate")
    a = ap.parse_args()

    table = pd.read_csv(config.STUDY_TABLE)
    if a.pilot:
        sel = select(table, patients=pd.read_csv(config.PILOT_PATIENTS).PatientID)
    elif a.positive:
        sel = table[table.diagnosis != "NEGATIVE"]
    elif a.all:
        sel = table
    elif a.studies_file:
        sel = select(table, studies=pd.read_csv(a.studies_file).StudyInstanceUID)
    else:
        sel = select(table, patients=a.patients)
    download(sel, modalities=a.modalities, dry_run=a.dry_run)


if __name__ == "__main__":
    main()
