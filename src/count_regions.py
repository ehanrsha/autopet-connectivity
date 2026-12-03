"""Count connected regions in a 3D binary mask under 6- or 26-connectivity."""
from __future__ import annotations

import numpy as np
from scipy import ndimage

_STRUCTURES = {
    6: ndimage.generate_binary_structure(3, 1),
    26: ndimage.generate_binary_structure(3, 3),
}


def voxel_volume_ml(spacing_mm) -> float:
    sx, sy, sz = (float(s) for s in spacing_mm)
    return sx * sy * sz / 1000.0


def count_regions(mask: np.ndarray, spacing_mm, connectivity: int, min_ml: float) -> dict:
    """Label `mask`, then keep components with volume >= min_ml.

    spacing_mm is the physical voxel size along the array's three axes
    (order does not matter for volume). Components strictly smaller than
    min_ml are dropped; a component exactly at min_ml is kept.
    """
    if connectivity not in _STRUCTURES:
        raise ValueError("connectivity must be 6 or 26")
    mask = np.asarray(mask, dtype=bool)
    if mask.ndim != 3:
        raise ValueError("mask must be 3D")

    vml = voxel_volume_ml(spacing_mm)
    labels, n = ndimage.label(mask, structure=_STRUCTURES[connectivity])
    sizes = np.bincount(labels.ravel(), minlength=n + 1)[1:]
    volumes = sizes * vml
    # small epsilon so float rounding never drops a component sitting exactly at the cutoff
    keep = volumes >= (min_ml - 1e-9)

    return {
        "connectivity": connectivity,
        "min_ml": min_ml,
        "n_prefilter": int(n),
        "n_retained": int(keep.sum()),
        "total_volume_ml": float(mask.sum() * vml),
        "retained_volume_ml": float(volumes[keep].sum()),
        "component_volumes_ml": volumes.tolist(),
    }
