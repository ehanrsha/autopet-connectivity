"""Build results/study_table.csv: one row per study with its SEG and PET series.

Run:  python -m src.study_table
Uses only the idc-index metadata shipped with the package (no image download).
"""
from __future__ import annotations

import pandas as pd
from idc_index import IDCClient

from src import config


def get_client() -> IDCClient:
    c = IDCClient()
    for idx in ("seg_index", "clinical_index"):
        c.fetch_index(idx)
    return c


def build_study_table(client: IDCClient | None = None) -> pd.DataFrame:
    c = client or get_client()
    cid = config.COLLECTION_ID
    series = c.sql_query(
        f"""
        SELECT x.PatientID, x.StudyInstanceUID, x.StudyDate, x.Modality,
               x.SeriesInstanceUID, x.series_size_MB, x.instanceCount,
               x.PatientAge, x.PatientSex,
               s.segmented_SeriesInstanceUID
        FROM index x LEFT JOIN seg_index s ON s.SeriesInstanceUID = x.SeriesInstanceUID
        WHERE x.collection_id = '{cid}' AND x.Modality IN ('SEG', 'PT')
        """
    )

    def agg(mod):
        d = series[series.Modality == mod]
        g = d.groupby("StudyInstanceUID")
        out = pd.DataFrame(
            {
                f"n_{mod}": g.size(),
                f"{mod}_SeriesInstanceUID": g.SeriesInstanceUID.agg(";".join),
                f"{mod}_size_MB": g.series_size_MB.sum().round(2),
            }
        )
        if mod == "SEG":
            out["SEG_references"] = g.segmented_SeriesInstanceUID.agg(lambda v: ";".join(map(str, v)))
        if mod == "PT":
            out["PT_n_slices"] = g.instanceCount.sum()
        return out

    studies = (
        series.groupby("StudyInstanceUID")[["PatientID", "StudyDate", "PatientAge", "PatientSex"]]
        .first()
        .join(agg("SEG"), how="left")
        .join(agg("PT"), how="left")
        .reset_index()
    )
    for mod in ("SEG", "PT"):
        studies[f"n_{mod}"] = studies[f"n_{mod}"].fillna(0).astype(int)

    # Does the SEG reference the PET series (expected) or something else (e.g. CT)?
    studies["SEG_refs_PET"] = studies.apply(
        lambda r: isinstance(r.PT_SeriesInstanceUID, str)
        and isinstance(r.SEG_references, str)
        and r.PT_SeriesInstanceUID in r.SEG_references.split(";"),
        axis=1,
    )

    # Diagnosis from the TCIA clinical table (one row per series; collapse to study)
    clin = c.get_clinical_table("fdg_pet_ct_lesions_clinical")
    diag = clin.groupby("study_uid").diagnosis.agg(lambda v: ";".join(sorted(set(v))))
    studies["diagnosis"] = studies.StudyInstanceUID.map(diag)

    flags = []
    for r in studies.itertuples():
        f = []
        if r.n_SEG != 1:
            f.append(f"n_SEG={r.n_SEG}")
        if r.n_PT != 1:
            f.append(f"n_PT={r.n_PT}")
        if not r.SEG_refs_PET:
            f.append("SEG_not_on_PET")
        if pd.isna(r.StudyDate):
            f.append("missing_date")
        if not isinstance(r.diagnosis, str) or ";" in r.diagnosis:
            f.append("diagnosis_missing_or_mixed")
        flags.append(";".join(f))
    studies["flags"] = flags

    cols = [
        "PatientID", "StudyInstanceUID", "StudyDate", "diagnosis", "PatientAge", "PatientSex",
        "n_SEG", "SEG_SeriesInstanceUID", "SEG_size_MB", "SEG_references", "SEG_refs_PET",
        "n_PT", "PT_SeriesInstanceUID", "PT_size_MB", "PT_n_slices", "flags",
    ]
    return studies[cols].sort_values(["PatientID", "StudyDate", "StudyInstanceUID"]).reset_index(drop=True)


def print_totals(t: pd.DataFrame) -> None:
    pos = t[t.diagnosis != "NEGATIVE"]
    gb = lambda s: s.sum() / 1024  # noqa: E731
    print(f"Patients:                 {t.PatientID.nunique()}")
    print(f"Studies:                  {len(t)}")
    print(f"Studies with SEG:         {(t.n_SEG > 0).sum()}")
    print(f"Studies flagged:          {(t["flags"] != '').sum()}")
    print(f"  {t["flags"][t["flags"] != ''].value_counts().to_dict()}")
    print(f"Diagnosis (studies):      {t.diagnosis.value_counts().to_dict()}")
    print(f"Positive-diagnosis patients: {pos.PatientID.nunique()} ({len(pos)} studies)")
    print(f"Download, all studies:    SEG {gb(t.SEG_size_MB):.1f} GB | SEG+PET {gb(t.SEG_size_MB + t.PT_size_MB):.1f} GB")
    print(f"Download, positive dx:    SEG {gb(pos.SEG_size_MB):.1f} GB | SEG+PET {gb(pos.SEG_size_MB + pos.PT_size_MB):.1f} GB")


if __name__ == "__main__":
    config.RESULTS_DIR.mkdir(exist_ok=True)
    table = build_study_table()
    table.to_csv(config.STUDY_TABLE, index=False)
    print(f"Wrote {config.STUDY_TABLE} ({len(table)} rows)\n")
    print_totals(table)
