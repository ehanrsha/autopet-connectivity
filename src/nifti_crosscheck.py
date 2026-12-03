"""QC check 5: compare our rebuilt mask with the authors' NIfTI SEG.nii.gz for a study.

The NIfTI release (Universitaet Tuebingen, fdat record wf9fy-txq84) is one large zip; extract
the two studies' SEG.nii.gz files by hand, then:

  python -m src.nifti_crosscheck <PatientID> <StudyInstanceUID> <path/to/SEG.nii.gz> [...]

(arguments repeat in groups of three). Writes results/nifti_crosscheck.csv. The NIfTI array
axes may be permuted/flipped relative to ours, so the comparison tries every axis flip and
reports the best voxel-wise agreement as well as raw voxel counts.
"""
from __future__ import annotations

import itertools
import sys

import nibabel as nib
import numpy as np
import pandas as pd

from src import config
from src.pipeline import load_mask


def compare(patient, study, nifti_path) -> dict:
    ours, sp = load_mask(patient, study)
    img = nib.load(str(nifti_path))
    arr = np.asarray(img.dataobj) > 0
    arr = np.transpose(arr, (2, 1, 0))  # NIfTI (x, y, z) -> (z, y, x)
    best = None
    if arr.shape == ours.shape:
        for flips in itertools.product((False, True), repeat=3):
            a = arr
            for ax, f in enumerate(flips):
                if f:
                    a = np.flip(a, ax)
            dice = 2 * (a & ours).sum() / max(a.sum() + ours.sum(), 1)
            if best is None or dice > best[0]:
                best = (dice, flips)
    return {
        "PatientID": patient, "StudyInstanceUID": study, "nifti": str(nifti_path),
        "voxels_ours": int(ours.sum()), "voxels_nifti": int(arr.sum()),
        "count_match": int(ours.sum()) == int(arr.sum()),
        "shape_ours": ours.shape, "shape_nifti": arr.shape,
        "nifti_zooms": tuple(float(z) for z in img.header.get_zooms()[:3]),
        "best_dice_after_flip": None if best is None else round(float(best[0]), 6),
        "flips_zyx": None if best is None else best[1],
    }


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or len(args) % 3:
        sys.exit(__doc__)
    rows = [compare(*args[i:i + 3]) for i in range(0, len(args), 3)]
    df = pd.DataFrame(rows)
    df.to_csv(config.RESULTS_DIR / "nifti_crosscheck.csv", index=False)
    print(df.to_string(index=False))
