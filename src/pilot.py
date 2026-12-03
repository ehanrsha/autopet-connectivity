"""20-patient pilot (checks only; does not change the endpoint).

  python -m src.pilot

Runs the full pipeline on results/pilot_patients.csv (seed 2026), saves
results/pilot_counts.csv, asserts the protocol checks, and saves
figures/pilot/<patient>_changed.png for every patient whose retained count differs at
1.0 mL plus figures/pilot/<patient>_unchanged.png for 5 random unchanged patients.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from src import config
from src.figures import change_figure
from src.run_all import run

PILOT_FIG = config.FIGURES_DIR / "pilot"


def main():
    patients = pd.read_csv(config.PILOT_PATIENTS).PatientID.tolist()
    counts, _, _ = run(patients, prefix="pilot_")
    assert (counts.n_pre_6 >= counts.n_pre_26).all(), "pre-filter 6-neighbor count < 26-neighbor count"
    assert (counts.total_vol_6 == counts.total_vol_26).all(), "total volume differs between rules"

    ch = counts[counts.n_ret_6_t1 != counts.n_ret_26_t1]
    un = counts[counts.n_ret_6_t1 == counts.n_ret_26_t1]
    rng = np.random.default_rng(config.RANDOM_SEED)
    un5 = un.iloc[sorted(rng.choice(len(un), size=min(5, len(un)), replace=False))]

    print("\nPilot, retained count at 1.0 mL:")
    for r in ch.itertuples():
        j = change_figure(r.PatientID, r.StudyInstanceUID, PILOT_FIG / f"{r.PatientID}_changed.png")
        kinds = j.kind.value_counts().to_dict() if len(j) else {}
        print(f"  CHANGED {r.PatientID}: 6-nb {r.n_ret_6_t1} vs 26-nb {r.n_ret_26_t1} retained "
              f"(pre-filter {r.n_pre_6} vs {r.n_pre_26}); diagonal contacts {kinds}. "
              + ("26-nb keeps MORE: pieces under 1 mL merged and crossed the cutoff."
                 if r.n_ret_26_t1 > r.n_ret_6_t1 else
                 "26-nb keeps FEWER: separate regions touching at an edge/corner were merged."))
    for r in un5.itertuples():
        change_figure(r.PatientID, r.StudyInstanceUID, PILOT_FIG / f"{r.PatientID}_unchanged.png")
    print(f"  {len(un)} unchanged; pictures for 5 of them: {un5.PatientID.tolist()}")
    print(f"\nFigures in {PILOT_FIG}. Pilot checks passed: pre-filter 6 >= 26 and identical total "
          f"volume for all {len(counts)} patients.")


if __name__ == "__main__":
    main()
