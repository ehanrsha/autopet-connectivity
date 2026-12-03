"""Post-hoc analyses (NOT prespecified in docs/protocol.md; report as such).

  python -m src.posthoc

1. Primary endpoint recomputed with the 4 patients excluded by QC check 4 added back. All 4
   have SEGs that reference the CT series instead of the PET; they were placed on the PET grid
   by position and passed QC checks 1-3, but highdicom's reconstruction cannot be compared on
   PET instances the SEG does not reference.
2. Uptake-screen flags: share of each flagged mask lying on PET voxels that are exactly 0
   (blanked PET), which identifies a benign cause for the flag.

Writes results/posthoc.json.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from src import config
from src.pipeline import count_all, load_mask, load_pet_volume, thr_tag
from src.rebuild_mask import read_pet_grid
from src.stats import cp

R = config.RESULTS_DIR


def main():
    c = pd.read_csv(R / "patient_counts.csv")
    t = thr_tag(config.MIN_VOLUME_ML)
    a6, a26 = f"n_ret_6_t{t}", f"n_ret_26_t{t}"

    ex = pd.read_csv(R / "exclusions.csv").query("stage == 'qc_fail'")
    added = []
    for pid, st in ex[["PatientID", "StudyInstanceUID"]].values:
        m, sp = load_mask(pid, st)
        r = count_all(m, sp)
        added.append({"PatientID": pid, a6: int(r[a6]), a26: int(r[a26])})
    k = int((c[a6] != c[a26]).sum()) + sum(r[a6] != r[a26] for r in added)
    n = len(c) + len(added)
    lo, hi = cp(k, n)

    flagged = c[c.uptake_flag.fillna(False).astype(bool)]
    up = []
    for pid, st in flagged[["PatientID", "StudyInstanceUID"]].values:
        m, _ = load_mask(pid, st)
        d = config.IDC_DIR / pid / st / "PT"
        v, _ = load_pet_volume(d, read_pet_grid(d))
        up.append({"PatientID": pid, "mask_voxels": int(m.sum()),
                   "frac_mask_on_zero_pet": round(float((v[m] == 0).mean()), 4)})

    out = {
        "note": "post hoc, not prespecified",
        "primary_including_qc4_failures": {
            "n_changed": k, "n": n, "pct": round(100 * k / n, 2),
            "ci95_pct": [round(100 * lo, 2), round(100 * hi, 2)], "added_patients": added,
        },
        "uptake_flags": up,
        "uptake_flags_all_on_zero_pet": all(u["frac_mask_on_zero_pet"] == 1.0 for u in up),
    }
    (R / "posthoc.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
