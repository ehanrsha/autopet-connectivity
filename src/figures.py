"""Publication figures (300 dpi PNG + PDF, Okabe-Ito colors) and per-patient change pictures.

  python -m src.figures          # fig1_example, fig2_paired, flow_diagram (+ CSVs behind them)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from src import config
from src.joins import best_join, find_joins, label_both
from src.pipeline import load_mask, load_pet_volume, study_dir
from src.rebuild_mask import read_pet_grid
from src.viz import OKABE_ITO, coronal_mip, label_cmap, label_coronal, outline, plt, relabel_compact, save, show_pet

PUB = config.FIGURES_DIR


def _load(patient, study, with_pet=True):
    mask, sp = load_mask(patient, study)
    pet = None
    if with_pet:
        grid = read_pet_grid(study_dir(patient, study) / "PT")
        pet, _ = load_pet_volume(study_dir(patient, study) / "PT", grid)
    return mask, sp, pet


def change_figure(patient, study, out_path, min_ml=config.MIN_VOLUME_ML):
    """Components colored by label under each rule: coronal projection + axial slice at a join."""
    mask, sp, pet = _load(patient, study)
    l6, n6, l26, n26 = label_both(mask)
    vml = float(np.prod(sp)) / 1000
    keep6 = np.flatnonzero(np.bincount(l6.ravel())[1:] * vml >= min_ml - 1e-9) + 1
    keep26 = np.flatnonzero(np.bincount(l26.ravel())[1:] * vml >= min_ml - 1e-9) + 1
    r6 = relabel_compact(np.where(np.isin(l6, keep6), l6, 0))
    r26 = relabel_compact(np.where(np.isin(l26, keep26), l26, 0))
    joins = find_joins(mask, sp, l6)
    j = best_join(joins)

    fig, ax = plt.subplots(1, 4, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1, 1, 1, 1]})
    for a, r, n, name in ((ax[0], r6, len(keep6), "6-neighbor"), (ax[1], r26, len(keep26), "26-neighbor")):
        show_pet(a, coronal_mip(pet), aspect=sp[0] / sp[2])
        a.imshow(np.ma.masked_equal(label_coronal(r), 0), cmap=label_cmap(max(r.max(), 1)), origin="lower",
                 aspect=sp[0] / sp[2], interpolation="nearest", alpha=0.85, vmin=0, vmax=max(r.max(), 1))
        a.set_title(f"{name}: {n} regions >= {min_ml:g} mL", fontsize=8)
    if j is not None:
        z, y, x = int(j.z), int(j.y), int(j.x)
        h = 20
        ys, xs = slice(max(y - h, 0), y + h), slice(max(x - h, 0), x + h)
        for a, lab, name in ((ax[2], relabel_compact(l6), "6"), (ax[3], relabel_compact(l26), "26")):
            show_pet(a, pet[z, ys, xs], aspect=sp[1] / sp[2], vmax=np.percentile(pet[z], 99.9))
            a.invert_yaxis()
            sub = lab[z, ys, xs]
            a.imshow(np.ma.masked_equal(sub, 0), cmap=label_cmap(max(lab.max(), 1)), aspect=sp[1] / sp[2],
                     interpolation="nearest", alpha=0.6, vmin=0, vmax=max(lab.max(), 1))
            a.plot(x - xs.start, y - ys.start, "+", c="k", ms=10, mew=1.2)
            a.set_title(f"axial z={z}, {name}-neighbor labels\n({j.kind} contact at +)", fontsize=8)
    else:
        for a in ax[2:]:
            a.axis("off")
    fig.suptitle(f"{patient}: retained regions 6-nb={len(keep6)}, 26-nb={len(keep26)}; "
                 f"pre-filter {n6} vs {n26}; diagonal contacts={len(joins)}", fontsize=9)
    save(fig, out_path)
    return joins


# ---------------------------------------------------------------- publication figures
def _changed(counts, t="1"):
    return counts[counts[f"n_ret_6_t{t}"] != counts[f"n_ret_26_t{t}"]]


def choose_fig1_patient(counts):
    """Pre-declared rule: among patients whose count differs at 1.0 mL, take the one whose
    best corner/edge join links the largest pair (by smaller-component volume); ties by PatientID."""
    best = None
    for r in _changed(counts).sort_values("PatientID").itertuples():
        mask, sp = load_mask(r.PatientID, r.StudyInstanceUID)
        j = best_join(find_joins(mask, sp), prefer="corner")
        if j is not None and (best is None or j.min_vol_ml > best[2].min_vol_ml):
            best = (r.PatientID, r.StudyInstanceUID, j)
    return best


def _overlay(ax, m, color, sp):
    """Voxel-exact colored overlay (no smoothing, so contacts are drawn as they are)."""
    if not m.any():
        return
    from matplotlib.colors import to_rgba
    rgba = np.zeros((*m.shape, 4))
    rgba[m] = to_rgba(color, 0.6)
    ax.imshow(rgba, aspect=sp[1] / sp[2], interpolation="nearest")


def fig1_example(counts):
    pick = choose_fig1_patient(counts)
    if pick is None:
        print("fig1: no patient with a changed count and a diagonal join")
        return
    patient, study, j = pick
    mask, sp, pet = _load(patient, study)
    l6, _, l26, _ = label_both(mask)
    z, y, x = int(j.z), int(j.y), int(j.x)
    a6, b6 = int(j.label_a), int(j.label_b)
    h = 12
    ys, xs = slice(max(y - h, 0), y + h + 1), slice(max(x - h, 0), x + h + 1)
    c_a, c_b, c_m = OKABE_ITO[0], OKABE_ITO[4], OKABE_ITO[2]

    fig, axes = plt.subplots(2, 4, figsize=(10, 5.4))
    # Row 1: axial slice + zoom, 6-neighbor (two colors) vs 26-neighbor (one color)
    for row, rule in enumerate(("6", "26")):
        ax = axes[row, 0]
        show_pet(ax, pet[z], aspect=sp[1] / sp[2], vmax=np.percentile(pet[z], 99.9))
        ax.invert_yaxis()
        ax.add_patch(plt.Rectangle((xs.start, ys.start), xs.stop - xs.start, ys.stop - ys.start,
                                   fill=False, ec="k", lw=0.8))
        ax.set_title(f"Axial slice, {rule}-neighbor", fontsize=8)
        # 3 consecutive slices around the join: the 3D neighborhood
        for k, dz in enumerate((-1, 0, 1)):
            a = axes[row, 1 + k]
            zz = min(max(z + dz, 0), mask.shape[0] - 1)
            show_pet(a, pet[zz, ys, xs], aspect=sp[1] / sp[2], vmax=np.percentile(pet[z], 99.9))
            a.invert_yaxis()
            sub6 = l6[zz, ys, xs]
            if rule == "6":
                for lab, col in ((a6, c_a), (b6, c_b)):
                    _overlay(a, sub6 == lab, col, sp)
            else:
                _overlay(a, np.isin(l26[zz, ys, xs], np.unique(l26[l6 == a6])), c_m, sp)
            # contact voxel on slice z, its diagonal partner on slice z + offset_z
            if dz == 0:
                a.plot(x - xs.start, y - ys.start, "+", c="k", ms=8, mew=1)
            if dz == j.offset[0] and dz != 0 or (dz == 0 and j.offset[0] == 0):
                a.plot(x + j.offset[2] - xs.start, y + j.offset[1] - ys.start, "x", c="k", ms=6, mew=1)
            a.set_title(f"slice z{dz:+d}", fontsize=8)
    axes[0, 0].set_ylabel("6-neighbor: 2 regions", fontsize=8)
    axes[1, 0].set_ylabel("26-neighbor: 1 region", fontsize=8)
    fig.text(0.5, 0.01, f"+ and x mark the two voxels of the {j.kind} contact between two 6-connected regions "
             f"({j.vol_a_ml:.1f} and {j.vol_b_ml:.1f} mL). Voxel {sp[2]:.2f}x{sp[1]:.2f}x{sp[0]:.2f} mm.",
             ha="center", fontsize=8)
    save(fig, PUB / "fig1_example.png", pdf=True)
    pd.DataFrame([{"PatientID": patient, "StudyInstanceUID": study, "z": z, "y": y, "x": x,
                   "kind": j.kind, "offset": str(j.offset), "vol_a_ml": j.vol_a_ml, "vol_b_ml": j.vol_b_ml}]
                 ).to_csv(PUB / "fig1_example.csv", index=False)
    print(f"fig1: {patient} ({j.kind} contact, {j.vol_a_ml:.1f} / {j.vol_b_ml:.1f} mL)")


def fig2_paired(counts, t="1"):
    a, b = counts[f"n_ret_6_t{t}"].to_numpy(), counts[f"n_ret_26_t{t}"].to_numpy()
    rng = np.random.default_rng(config.RANDOM_SEED)
    ja, jb = rng.uniform(-0.2, 0.2, len(a)), rng.uniform(-0.2, 0.2, len(b))
    ch = a != b
    zoom = 30
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.2))
    for ax, lim, title in ((axes[0], max(a.max(), b.max()) + 1, "A  All patients"),
                           (axes[1], zoom, f"B  Zoom: up to {zoom} regions")):
        ax.plot([0, lim], [0, lim], c="0.6", lw=0.8, zorder=0)
        ax.scatter(a[~ch] + ja[~ch], b[~ch] + jb[~ch], s=8, c=OKABE_ITO[4], alpha=0.5, lw=0, label="same count")
        ax.scatter(a[ch] + ja[ch], b[ch] + jb[ch], s=14, c=OKABE_ITO[5], lw=0, label="count differs")
        ax.set_xlabel("Regions retained, 6-neighbor")
        ax.set_ylabel("Regions retained, 26-neighbor")
        ax.set_xlim(-0.5, lim); ax.set_ylim(-0.5, lim)
        ax.set_aspect("equal")
        ax.set_title(title, loc="left", fontsize=9)
    n_out = int(((a > zoom) | (b > zoom)).sum())
    axes[1].text(0.98, 0.02, f"{n_out} patients with >{zoom} regions not shown", transform=axes[1].transAxes,
                 ha="right", va="bottom", fontsize=7, color="0.4")
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")
    save(fig, PUB / "fig2_paired.png", pdf=True)
    counts[["PatientID", f"n_ret_6_t{t}", f"n_ret_26_t{t}"]].to_csv(PUB / "fig2_paired.csv", index=False)
    print(f"fig2: {len(a)} patients, {ch.sum()} off-diagonal. Caption: points jittered by up to +/-0.2 "
          "in both axes for visibility.")


def flow_diagram(prefix=""):
    flow = pd.read_csv(config.RESULTS_DIR / f"{prefix}flow.csv").set_index("step").n
    boxes = [
        (f"FDG-PET-CT-Lesions in IDC\n{flow['Studies in collection']} studies, "
         f"{flow['Patients in collection']} patients", None),
        (f"Mask-positive studies (>=1 labeled voxel)\n{flow['Mask-positive studies']} studies, "
         f"{flow['Patients with >=1 mask-positive study']} patients",
         f"Empty mask: {flow['Studies with empty mask']} studies"),
        (f"One study per patient selected\n{flow['Patients with a selected study']} patients",
         f"Not placeable on PET grid: {flow['Mask-positive studies not placeable on PET grid']} studies\n"
         f"Patients with no placeable study: {flow['Patients with no placeable study']}"),
        (f"Analysed\n{flow['Patients analysed']} patients",
         f"Excluded at QC: {flow['Patients excluded at QC']}\n"
         f"Processing error: {flow['Patients with processing error']}"),
    ]
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    ax.axis("off")
    ys = np.linspace(0.9, 0.1, len(boxes))
    for i, ((main, side), y) in enumerate(zip(boxes, ys)):
        ax.text(0.3, y, main, ha="center", va="center", fontsize=9,
                bbox=dict(boxstyle="round,pad=0.5", fc="white", ec="k", lw=0.8))
        if i:
            ax.annotate("", xy=(0.3, y + 0.075), xytext=(0.3, ys[i - 1] - 0.075),
                        arrowprops=dict(arrowstyle="->", lw=0.8))
        if side:
            ym = (y + ys[i - 1]) / 2
            ax.text(0.78, ym, side, ha="center", va="center", fontsize=8,
                    bbox=dict(boxstyle="round,pad=0.4", fc="0.95", ec="0.5", lw=0.6))
            ax.annotate("", xy=(0.57, ym), xytext=(0.3, ym), arrowprops=dict(arrowstyle="->", lw=0.6, color="0.4"))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    save(fig, PUB / f"{prefix}flow_diagram.png", pdf=True)
    flow.to_csv(PUB / f"{prefix}flow_diagram.csv")
    print("flow diagram saved")


def main(pilot=False):
    global PUB
    if pilot:
        PUB = config.FIGURES_DIR / "pilot"
    counts = pd.read_csv(config.RESULTS_DIR / ("pilot_counts.csv" if pilot else "patient_counts.csv"))
    fig1_example(counts)
    fig2_paired(counts)
    flow_diagram("pilot_" if pilot else "")


if __name__ == "__main__":
    import sys

    main("--pilot" in sys.argv)
