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


def select_study(studies: pd.DataFrame, labeled_voxels: pd.Series) -> tuple[str | None, str]:
    """Pick one study for a patient.

    studies: that patient's rows of the study table.
    labeled_voxels: StudyInstanceUID -> number of labeled voxels in its SEG.
    Rule: earliest StudyDate among studies with >=1 labeled voxel; ties broken by
    lowest StudyInstanceUID (string order). Returns (uid or None, reason).
    """
    s = studies.assign(labeled=studies.StudyInstanceUID.map(labeled_voxels))
    if s.labeled.isna().any():
        return None, "labeled voxel count unavailable for a study"
    s = s[s.labeled > 0]
    if s.empty:
        return None, "no study with a labeled voxel"
    if s.StudyDate.isna().any():
        return None, "missing StudyDate (OPEN QUESTION in protocol)"
    s = s.sort_values(["StudyDate", "StudyInstanceUID"], key=lambda c: c.astype(str))
    return s.StudyInstanceUID.iloc[0], f"selected from {len(s)} positive-mask studies"


if __name__ == "__main__":
    t = pd.read_csv(config.STUDY_TABLE)
    p = sample_pilot(t)
    p.to_csv(config.PILOT_PATIENTS, index=False)
    sub = t[t.PatientID.isin(p.PatientID)]
    print(f"Pilot: {len(p)} patients, {len(sub)} studies -> {config.PILOT_PATIENTS}")
    print(sub.groupby("PatientID").diagnosis.first().value_counts().to_dict())
