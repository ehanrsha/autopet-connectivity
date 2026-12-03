"""Cohort helpers: pilot sampling and one-study-per-patient selection (docs/protocol.md)."""
from __future__ import annotations

import numpy as np
import pandas as pd

from src import config


def positive_patients(table: pd.DataFrame) -> list[str]:
    """Patients with at least one study whose TCIA diagnosis is not NEGATIVE (sorted)."""
    return sorted(table.loc[table.diagnosis != "NEGATIVE", "PatientID"].unique())


def sample_pilot(table: pd.DataFrame, n: int = config.N_PILOT_PATIENTS,
                 seed: int = config.RANDOM_SEED) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    pts = positive_patients(table)
    chosen = sorted(rng.choice(pts, size=n, replace=False).tolist())
    return pd.DataFrame({"PatientID": chosen})


def candidate_order(studies: pd.DataFrame, labeled_voxels: pd.Series) -> list[str]:
    """A patient's mask-positive studies in protocol order.

    studies: that patient's rows of the study table.
    labeled_voxels: StudyInstanceUID -> labeled voxels in its SEG.
    Order: earliest StudyDate first, undated studies after all dated ones,
    ties by lowest StudyInstanceUID (string order). The first one that can be
    placed on its PET grid is selected (placeability is checked by the caller).
    """
    s = studies.assign(labeled=studies.StudyInstanceUID.map(labeled_voxels))
    if s.labeled.isna().any():
        raise ValueError("labeled voxel count missing for a study of this patient")
    s = s[s.labeled > 0].copy()
    s["_undated"] = s.StudyDate.isna()
    s["_date"] = s.StudyDate.fillna("").astype(str)
    s["_uid"] = s.StudyInstanceUID.astype(str)
    s = s.sort_values(["_undated", "_date", "_uid"])
    return s.StudyInstanceUID.tolist()


if __name__ == "__main__":
    t = pd.read_csv(config.STUDY_TABLE)
    p = sample_pilot(t)
    p.to_csv(config.PILOT_PATIENTS, index=False)
    sub = t[t.PatientID.isin(p.PatientID)]
    print(f"Pilot: {len(p)} patients, {len(sub)} studies -> {config.PILOT_PATIENTS}")
    print(sub.groupby("PatientID").diagnosis.first().value_counts().to_dict())
