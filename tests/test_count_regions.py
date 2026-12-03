import numpy as np
import pytest

from src.count_regions import count_regions

ISO = (1.0, 1.0, 1.0)


def _cubes(offset):
    """Two 2x2x2 cubes; the second is shifted by `offset` from the first."""
    m = np.zeros((10, 10, 10), bool)
    m[1:3, 1:3, 1:3] = True
    a, b, c = (1 + o for o in offset)
    m[a : a + 2, b : b + 2, c : c + 2] = True
    return m


@pytest.mark.parametrize(
    "offset, n6, n26",
    [
        ((2, 0, 0), 1, 1),  # share a face
        ((2, 2, 2), 2, 1),  # touch only at a corner
        ((2, 2, 0), 2, 1),  # touch only along an edge
        ((3, 0, 0), 2, 2),  # one empty voxel apart
    ],
)
def test_fake_shapes(offset, n6, n26):
    m = _cubes(offset)
    r6 = count_regions(m, ISO, 6, 0.0)
    r26 = count_regions(m, ISO, 26, 0.0)
    assert (r6["n_prefilter"], r26["n_prefilter"]) == (n6, n26)
    assert r6["total_volume_ml"] == r26["total_volume_ml"]


def test_one_ml_threshold():
    # voxel = 2x2x2 mm = 0.008 mL; 125 voxels = 1.0 mL exactly, 124 = 0.992 mL
    sp = (2.0, 2.0, 2.0)
    m = np.zeros((20, 20, 40), bool)
    m[0:5, 0:5, 0:5] = True  # 125 voxels -> 1.000 mL (kept)
    under = np.zeros_like(m)
    under[10:15, 10:15, 20:25] = True
    under[10, 10, 20] = False  # 124 voxels -> 0.992 mL (dropped)
    m |= under
    r = count_regions(m, sp, 6, 1.0)
    assert r["n_prefilter"] == 2
    assert r["n_retained"] == 1
    assert r["retained_volume_ml"] == pytest.approx(1.0)


def test_empty_mask():
    r = count_regions(np.zeros((5, 5, 5), bool), ISO, 26, 1.0)
    assert r["n_prefilter"] == r["n_retained"] == 0
    assert r["total_volume_ml"] == 0.0


def test_anisotropic_spacing():
    m = np.zeros((10, 10, 10), bool)
    m[0:2, 0:3, 0:4] = True  # 24 voxels
    r = count_regions(m, (3.0, 2.0, 4.0), 6, 0.0)  # 24 mm^3 per voxel
    assert r["total_volume_ml"] == pytest.approx(24 * 24 / 1000)


def test_merge_can_increase_retained_count():
    # Two 0.6 mL pieces touching at a corner: dropped under 6, merged (1.2 mL) and kept under 26.
    sp = (1.0, 1.0, 1.0)
    m = np.zeros((30, 30, 30), bool)
    m[0:10, 0:10, 0:6] = True  # 600 voxels = 0.6 mL
    m[10:20, 10:20, 6:12] = True  # corner contact at (9,9,5)-(10,10,6)
    assert count_regions(m, sp, 6, 1.0)["n_retained"] == 0
    assert count_regions(m, sp, 26, 1.0)["n_retained"] == 1


def test_candidate_order_rules():
    import pandas as pd

    from src.cohort import candidate_order

    s = pd.DataFrame({
        "StudyInstanceUID": ["1.9", "1.10", "1.2", "1.3", "1.4"],
        "StudyDate": ["2002-01-01", "2002-01-01", "2001-05-05", None, "2000-01-01"],
    })
    vox = pd.Series({"1.9": 5, "1.10": 7, "1.2": 3, "1.3": 9, "1.4": 0})
    # 1.4 is earliest but empty; same-date tie broken by string order ("1.10" < "1.9"); undated last
    assert candidate_order(s, vox) == ["1.2", "1.10", "1.9", "1.3"]


def test_find_joins_corner_and_edge():
    from src.joins import find_joins

    m = _cubes((2, 2, 2))  # corner contact
    j = find_joins(m, ISO)
    assert len(j) == 1 and j.kind.iloc[0] == "corner"
    j = find_joins(_cubes((2, 2, 0)), ISO)  # edge contact along 2 voxels: 2 edge + 2 corner pairs
    assert (j.kind == "edge").sum() == 2 and len(j) == 4
    assert find_joins(_cubes((2, 0, 0)), ISO).empty  # face contact: already one 6-component
