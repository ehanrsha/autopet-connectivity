"""Shared plotting helpers (colorblind-safe Okabe-Ito palette)."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from scipy import ndimage  # noqa: E402

OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000"]

plt.rcParams.update({
    "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
    "savefig.dpi": 300, "savefig.bbox": "tight", "font.family": "DejaVu Sans",
})


def label_cmap(n):
    cols = [(0, 0, 0, 0)] + [OKABE_ITO[i % 7] for i in range(n)]
    return ListedColormap(cols)


def coronal_mip(vol):
    """(z, y, x) -> coronal MIP (z, x), head at top when shown with origin='lower'."""
    return vol.max(axis=1)


def label_coronal(labels):
    """Coronal projection of a label image: the label of the first (most anterior) labelled voxel."""
    lab = labels
    has = lab > 0
    first = np.argmax(has, axis=1)
    proj = np.take_along_axis(lab, first[:, None, :], axis=1)[:, 0, :]
    proj[~has.any(axis=1)] = 0
    return proj


def outline(mask2d):
    return mask2d & ~ndimage.binary_erosion(mask2d)


def relabel_compact(labels):
    """Renumber labels 1..n by decreasing size so colors are stable and the big ones come first."""
    ids, counts = np.unique(labels[labels > 0], return_counts=True)
    order = ids[np.argsort(-counts)]
    lut = np.zeros(labels.max() + 1, int)
    lut[order] = np.arange(1, len(order) + 1)
    return lut[labels]


def show_pet(ax, img, aspect, vmax=None, title=None):
    vmax = vmax if vmax is not None else np.percentile(img, 99.5)
    ax.imshow(img, cmap="gray_r", vmin=0, vmax=vmax, origin="lower", aspect=aspect, interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([])
    if title:
        ax.set_title(title, fontsize=8)


def save(fig, path, pdf=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    if pdf:
        fig.savefig(path.with_suffix(".pdf"))
    plt.close(fig)
