"""Locate where separate 6-connected components touch only by an edge or corner
(i.e. the places where 26-connectivity merges them)."""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
from scipy import ndimage

S6 = ndimage.generate_binary_structure(3, 1)
S26 = ndimage.generate_binary_structure(3, 3)

# Edge/corner offsets (in 26 but not 6), one of each +/- pair
_DIAG = [o for o in itertools.product((-1, 0, 1), repeat=3) if sum(map(abs, o)) >= 2 and o > (0, 0, 0)]


def _shifted(a, off):
    """Views a[p] and a[p+off] over all p where both are inside the array."""
    src, dst = [], []
    for d, n in zip(off, a.shape):
        src.append(slice(max(0, -d), n - max(0, d)))
        dst.append(slice(max(0, d), n - max(0, -d)))
    return a[tuple(src)], a[tuple(dst)], tuple(s.start for s in src)


def label_both(mask):
    l6, n6 = ndimage.label(mask, S6)
    l26, n26 = ndimage.label(mask, S26)
    return l6, n6, l26, n26


def find_joins(mask, spacing, l6=None) -> pd.DataFrame:
    """One row per diagonal contact between two different 6-components."""
    if l6 is None:
        l6, _ = ndimage.label(mask, S6)
    vml = float(np.prod(spacing)) / 1000.0
    vols = np.bincount(l6.ravel()) * vml
    rows = []
    for off in _DIAG:
        a, b, start = _shifted(l6, off)
        hit = (a > 0) & (b > 0) & (a != b)
        if not hit.any():
            continue
        idx = np.argwhere(hit)
        for p in idx:
            la, lb = int(a[tuple(p)]), int(b[tuple(p)])
            z, y, x = (int(p[i] + start[i]) for i in range(3))
            rows.append(dict(z=z, y=y, x=x, offset=off, kind="corner" if sum(map(abs, off)) == 3 else "edge",
                             label_a=min(la, lb), label_b=max(la, lb),
                             vol_a_ml=vols[la], vol_b_ml=vols[lb]))
    df = pd.DataFrame(rows)
    if not df.empty:
        df["min_vol_ml"] = df[["vol_a_ml", "vol_b_ml"]].min(axis=1)
    return df


def best_join(joins: pd.DataFrame, prefer: str | None = None):
    """The most visible join: largest smaller-component volume (optionally prefer a kind)."""
    if joins.empty:
        return None
    j = joins
    if prefer and (joins.kind == prefer).any():
        j = joins[joins.kind == prefer]
    return j.sort_values(["min_vol_ml", "z", "y", "x"], ascending=[False, True, True, True]).iloc[0]
