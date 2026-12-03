"""QC pictures: PET coronal MIP with the mask MIP outline, plus 3 axial slices through
the largest lesion with the mask outlined. Summarizes qc_checks failures in plain English.

  python -m src.check_masks --pilot          # every pilot study
  python -m src.check_masks --changed        # every analysed patient whose count changed
  python -m src.check_masks --patients ID ...
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
from scipy import ndimage

from src import config
from src.pipeline import load_mask, load_pet_volume, study_dir
from src.rebuild_mask import read_pet_grid
from src.viz import OKABE_ITO, coronal_mip, outline, plt, save, show_pet

QC_FIG_DIR = config.FIGURES_DIR / "qc"


def qc_figure(patient, study, out_dir=QC_FIG_DIR):
    mask, sp = load_mask(patient, study)
    grid = read_pet_grid(study_dir(patient, study) / "PT")
    pet, _ = load_pet_volume(study_dir(patient, study) / "PT", grid)
    sz, sy, sx = sp

    fig = plt.figure(figsize=(10, 5.2))
    gs = fig.add_gridspec(2, 4, width_ratios=[1.2, 1, 1, 1])
    ax = fig.add_subplot(gs[:, 0])
    show_pet(ax, coronal_mip(pet), aspect=sz / sx, title="PET coronal MIP + mask MIP outline")
    mm = mask.any(axis=1)
    yy, xx = np.nonzero(outline(mm))
    ax.scatter(xx, yy, s=0.3, c=OKABE_ITO[5], linewidths=0)

    if mask.any():
        lab, n = ndimage.label(mask, ndimage.generate_binary_structure(3, 3))
        big = np.argmax(np.bincount(lab.ravel())[1:]) + 1
        zs = np.flatnonzero((lab == big).any(axis=(1, 2)))
        picks = [zs[0], zs[len(zs) // 2], zs[-1]] if len(zs) >= 3 else list(zs) * (3 // max(len(zs), 1))
        ys, xs = np.nonzero((lab == big).any(axis=0))
        cy, cx = int(ys.mean()), int(xs.mean())
        h = 40
        y0, y1 = max(cy - h, 0), min(cy + h, mask.shape[1])
        x0, x1 = max(cx - h, 0), min(cx + h, mask.shape[2])
        for i, z in enumerate(picks[:3]):
            a = fig.add_subplot(gs[0, 1 + i])
            show_pet(a, pet[z, y0:y1, x0:x1], aspect=sy / sx, vmax=np.percentile(pet[z], 99.9),
                     title=f"axial z={z}")
            a.invert_yaxis()
            oy, ox = np.nonzero(outline(mask[z, y0:y1, x0:x1]))
            a.scatter(ox, oy, s=2, c=OKABE_ITO[5], linewidths=0)
            b = fig.add_subplot(gs[1, 1 + i])
            show_pet(b, pet[z], aspect=sy / sx, vmax=np.percentile(pet[z], 99.9), title=f"full slice z={z}")
            b.invert_yaxis()
            oy, ox = np.nonzero(outline(mask[z]))
            b.scatter(ox, oy, s=0.5, c=OKABE_ITO[5], linewidths=0)
            b.add_patch(plt.Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec=OKABE_ITO[4], lw=0.6))
    fig.suptitle(f"{patient}  {study[-12:]}  labeled voxels={int(mask.sum())}", fontsize=9)
    save(fig, out_dir / f"{patient}_{study[-12:]}.png")


def summarize(qc: pd.DataFrame):
    names = {"qc1_geometry": "mask grid differs from the PET grid read independently",
             "qc2_voxels_eq_frame_sum": "voxels were lost or duplicated while placing frames",
             "qc3_slices_eq_frames": "frames landed on the wrong number of PET slices",
             "qc4_highdicom_match": "our rebuild disagrees with highdicom's own reconstruction"}
    fails = qc[~qc.qc_pass]
    print(f"QC: {len(qc) - len(fails)} of {len(qc)} studies pass checks 1-4.")
    for r in fails.itertuples():
        bad = [names[c] for c in names if not getattr(r, c)]
        print(f"  {r.PatientID}: " + "; ".join(bad))
    fl = qc[qc.uptake_flag.fillna(False).astype(bool)]
    print(f"Uptake screen: {len(fl)} studies flagged for visual review" + (f": {fl.PatientID.tolist()}" if len(fl) else "."))


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--pilot", action="store_true")
    g.add_argument("--changed", action="store_true")
    g.add_argument("--patients", nargs="+")
    a = ap.parse_args()
    if a.pilot:
        df = pd.read_csv(config.RESULTS_DIR / "pilot_counts.csv")
        summarize(pd.read_csv(config.RESULTS_DIR / "pilot_qc_checks.csv"))
    else:
        df = pd.read_csv(config.RESULTS_DIR / "patient_counts.csv")
        if a.changed:
            df = df[df.n_ret_6_t1 != df.n_ret_26_t1]
        else:
            df = df[df.PatientID.isin(a.patients)]
    for r in df.itertuples():
        qc_figure(r.PatientID, r.StudyInstanceUID)
    print(f"Saved {len(df)} QC figures to {QC_FIG_DIR}")


if __name__ == "__main__":
    main()
