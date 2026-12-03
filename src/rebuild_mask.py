"""Rebuild a DICOM SEG lesion mask on its PET grid, restoring omitted empty slices.

Array convention: mask[z, y, x] where z runs along the PET slice normal in increasing
position, y = image rows, x = image columns. spacing_mm = (z, row, column) spacing in mm.

Run on one study:  python -m src.rebuild_mask <seg.dcm> <pet_dir>
"""
from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path

import highdicom as hd
import numpy as np
import pydicom

from src.config import POSITION_TOL_MM


@dataclass
class PetGrid:
    rows: int
    cols: int
    pixel_spacing: tuple[float, float]  # (row spacing, column spacing) mm
    orientation: np.ndarray  # 6 direction cosines (ImageOrientationPatient)
    normal: np.ndarray
    positions: np.ndarray  # (n, 3) ImagePositionPatient, sorted along normal
    sop_uids: list[str]
    files: list[Path] = field(default_factory=list)
    frame_of_reference: str | None = None
    series_uid: str | None = None

    @property
    def shape(self):
        return (len(self.sop_uids), self.rows, self.cols)

    @property
    def slice_positions(self):
        return self.positions @ self.normal

    @property
    def slice_spacing(self) -> float:
        d = np.diff(self.slice_positions)
        return float(np.median(d)) if len(d) else 1.0

    @property
    def spacing_mm(self):
        return (self.slice_spacing, *self.pixel_spacing)


def _normal(iop) -> np.ndarray:
    iop = np.asarray(iop, float)
    return np.cross(iop[:3], iop[3:])


def read_pet_grid(pet_dir) -> PetGrid:
    files = sorted(Path(pet_dir).glob("*.dcm"))
    if not files:
        raise FileNotFoundError(f"no .dcm files in {pet_dir}")
    hdrs = [pydicom.dcmread(f, stop_before_pixels=True) for f in files]
    iop = np.asarray(hdrs[0].ImageOrientationPatient, float)
    n = _normal(iop)
    for h in hdrs:
        if not np.allclose(np.asarray(h.ImageOrientationPatient, float), iop, atol=1e-4):
            raise ValueError("PET slices have differing ImageOrientationPatient")
        if (h.Rows, h.Columns) != (hdrs[0].Rows, hdrs[0].Columns):
            raise ValueError("PET slices have differing matrix size")
    pos = np.array([np.asarray(h.ImagePositionPatient, float) for h in hdrs])
    order = np.argsort(pos @ n)
    hdrs = [hdrs[i] for i in order]
    return PetGrid(
        rows=int(hdrs[0].Rows),
        cols=int(hdrs[0].Columns),
        pixel_spacing=tuple(float(v) for v in hdrs[0].PixelSpacing),
        orientation=iop,
        normal=n,
        positions=pos[order],
        sop_uids=[str(h.SOPInstanceUID) for h in hdrs],
        files=[files[i] for i in order],
        frame_of_reference=str(getattr(hdrs[0], "FrameOfReferenceUID", "")) or None,
        series_uid=str(hdrs[0].SeriesInstanceUID),
    )


def _frame_metadata(seg) -> list[dict]:
    """Per-frame segment number, referenced source SOPInstanceUID and position."""
    out = []
    for fg in seg.PerFrameFunctionalGroupsSequence:
        d = {"segment": None, "ref_uid": None, "ipp": None}
        if "SegmentIdentificationSequence" in fg:
            d["segment"] = int(fg.SegmentIdentificationSequence[0].ReferencedSegmentNumber)
        if "DerivationImageSequence" in fg:
            for der in fg.DerivationImageSequence:
                for src in getattr(der, "SourceImageSequence", []):
                    d["ref_uid"] = str(src.ReferencedSOPInstanceUID)
        if "PlanePositionSequence" in fg:
            d["ipp"] = np.asarray(fg.PlanePositionSequence[0].ImagePositionPatient, float)
        out.append(d)
    return out


def _shared(seg, seq_name):
    sfg = seg.SharedFunctionalGroupsSequence[0]
    return getattr(sfg, seq_name)[0] if seq_name in sfg else None


def inplane_flips(seg_iop, pet_iop, atol=1e-4) -> tuple[bool, bool]:
    """Which in-plane axes of the SEG run opposite to the PET's.

    IOP[:3] is the direction of increasing column index (along a row),
    IOP[3:] the direction of increasing row index. Each SEG axis must equal
    the PET axis or its exact negative; anything else is an error.
    Returns (flip_rows, flip_cols).
    """
    s, p = np.asarray(seg_iop, float), np.asarray(pet_iop, float)
    out = []
    for sl in (slice(3, 6), slice(0, 3)):  # row axis first, then column axis
        if np.allclose(s[sl], p[sl], atol=atol):
            out.append(False)
        elif np.allclose(s[sl], -p[sl], atol=atol):
            out.append(True)
        else:
            raise ValueError(f"SEG orientation {s.tolist()} is not an axis flip of PET {p.tolist()}")
    return out[0], out[1]


def align_inplane(frames, meta, seg_iop, grid: PetGrid, flip_rows: bool, flip_cols: bool):
    """Flip frames onto PET in-plane order and move each frame's origin to the
    pixel that becomes PET pixel (0, 0), so position checks compare like with like."""
    if not (flip_rows or flip_cols):
        return frames, meta
    s = np.asarray(seg_iop, float)
    row_spacing, col_spacing = grid.pixel_spacing
    shift = np.zeros(3)
    if flip_rows:
        frames = frames[:, ::-1, :]
        shift += (grid.rows - 1) * row_spacing * s[3:]
    if flip_cols:
        frames = frames[:, :, ::-1]
        shift += (grid.cols - 1) * col_spacing * s[:3]
    meta = [{**m, "ipp": None if m["ipp"] is None else m["ipp"] + shift} for m in meta]
    return np.ascontiguousarray(frames), meta


def place_frames(grid: PetGrid, frames: np.ndarray, meta: list[dict], tol_mm: float = POSITION_TOL_MM):
    """Put each 2D frame on its PET slice. Returns (mask, slice_index_per_frame, methods)."""
    uid_to_k = {u: k for k, u in enumerate(grid.sop_uids)}
    slice_pos = grid.slice_positions
    mask = np.zeros(grid.shape, dtype=bool)
    ks, methods = [], []
    for i, m in enumerate(meta):
        if m["ref_uid"] is not None and m["ref_uid"] in uid_to_k:
            k, how = uid_to_k[m["ref_uid"]], "uid"
            if m["ipp"] is not None and np.linalg.norm(m["ipp"] - grid.positions[k]) > tol_mm:
                raise ValueError(f"frame {i}: referenced PET slice position disagrees with frame position")
        elif m["ipp"] is not None:
            p = float(m["ipp"] @ grid.normal)
            k = int(np.argmin(np.abs(slice_pos - p)))
            if np.linalg.norm(m["ipp"] - grid.positions[k]) > tol_mm:
                raise ValueError(f"frame {i}: no PET slice within {tol_mm} mm of frame position")
            how = "position"
        else:
            raise ValueError(f"frame {i}: neither referenced UID nor position available")
        mask[k] |= frames[i].astype(bool)
        ks.append(k)
        methods.append(how)
    return mask, ks, methods


def rebuild_on_pet_grid(seg_path, pet_dir, segment_numbers=None):
    """Return (mask[z,y,x] bool, spacing_mm (z,row,col), info dict)."""
    grid = read_pet_grid(pet_dir)
    seg = hd.seg.segread(str(seg_path))
    warnings: list[str] = []

    segments = {int(s.SegmentNumber): str(s.SegmentLabel) for s in seg.SegmentSequence}
    if segment_numbers is None:
        segment_numbers = sorted(segments)
    if len(segments) != 1:
        warnings.append(f"SEG has {len(segments)} segments: {segments}; using {segment_numbers}")

    # Geometry checks against the PET grid
    if (int(seg.Rows), int(seg.Columns)) != (grid.rows, grid.cols):
        raise ValueError(f"SEG matrix {(seg.Rows, seg.Columns)} != PET {(grid.rows, grid.cols)}")
    pm = _shared(seg, "PixelMeasuresSequence")
    if pm is not None and not np.allclose(np.asarray(pm.PixelSpacing, float), grid.pixel_spacing, atol=1e-4):
        raise ValueError(f"SEG PixelSpacing {list(pm.PixelSpacing)} != PET {grid.pixel_spacing}")
    po = _shared(seg, "PlaneOrientationSequence")
    seg_iop = np.asarray(po.ImageOrientationPatient, float) if po is not None else grid.orientation
    flip_rows, flip_cols = inplane_flips(seg_iop, grid.orientation)
    if flip_rows or flip_cols:
        warnings.append(f"SEG in-plane axes reversed vs PET (flip_rows={flip_rows}, flip_cols={flip_cols}); "
                        "frames flipped onto the PET grid and positions re-verified")
    seg_for = str(getattr(seg, "FrameOfReferenceUID", "")) or None
    if seg_for and grid.frame_of_reference and seg_for != grid.frame_of_reference:
        warnings.append("SEG FrameOfReferenceUID differs from PET")
    ref_series = {str(s.SeriesInstanceUID) for s in getattr(seg, "ReferencedSeriesSequence", [])}
    if ref_series and grid.series_uid not in ref_series:
        warnings.append(f"SEG ReferencedSeriesSequence does not include the PET series")

    pixels = np.asarray(seg.pixel_array)
    if pixels.ndim == 2:
        pixels = pixels[None]
    meta = _frame_metadata(seg)
    if len(meta) != pixels.shape[0]:
        raise ValueError("number of frames does not match per-frame metadata")

    keep = [i for i, m in enumerate(meta) if m["segment"] is None or m["segment"] in segment_numbers]
    frames = pixels[keep] > 0
    meta = [meta[i] for i in keep]
    frames, meta = align_inplane(frames, meta, seg_iop, grid, flip_rows, flip_cols)
    mask, ks, methods = place_frames(grid, frames, meta)

    nonempty = [i for i in range(len(frames)) if frames[i].any()]
    occupied = np.flatnonzero(mask.reshape(mask.shape[0], -1).any(1))
    if len({ks[i] for i in nonempty}) != len(nonempty):
        warnings.append("more than one non-empty frame maps to the same PET slice")

    info = {
        "segments": segments,
        "pet_shape": grid.shape,
        "spacing_mm": grid.spacing_mm,
        "n_frames": len(frames),
        "n_nonempty_frames": len(nonempty),
        "n_occupied_slices": int(len(occupied)),
        "labeled_voxels": int(mask.sum()),
        "frame_pixel_sum": int(frames.sum()),
        "match_methods": {m: methods.count(m) for m in set(methods)},
        "slice_spacing_range_mm": (
            (float(np.diff(grid.slice_positions).min()), float(np.diff(grid.slice_positions).max()))
            if grid.shape[0] > 1 else (None, None)
        ),
        "warnings": warnings,
    }
    sp = np.diff(grid.slice_positions)
    if len(sp) and (sp.max() - sp.min()) > POSITION_TOL_MM:
        warnings.append(f"non-uniform PET slice spacing {sp.min():.4f}-{sp.max():.4f} mm")

    # Independent cross-check with highdicom's own source-grid reconstruction
    # (independent of our frame-to-slice placement; uses the same in-plane flip)
    info["inplane_flips"] = {"rows": flip_rows, "cols": flip_cols}
    try:
        hd_arr = seg.get_pixels_by_source_instance(
            source_sop_instance_uids=grid.sop_uids,
            segment_numbers=list(segment_numbers),
            combine_segments=True,
            assert_missing_frames_are_empty=True,
            ignore_spatial_locations=True,  # we verify positions ourselves above
        )
        if flip_rows:
            hd_arr = hd_arr[:, ::-1, :]
        if flip_cols:
            hd_arr = hd_arr[:, :, ::-1]
        info["highdicom_agrees"] = bool(np.array_equal(hd_arr > 0, mask))
    except Exception as e:  # report, do not hide
        info["highdicom_agrees"] = None
        warnings.append(f"highdicom cross-check unavailable: {type(e).__name__}: {e}")
    return mask, grid.spacing_mm, info


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    m, sp, info = rebuild_on_pet_grid(sys.argv[1], sys.argv[2])
    for k, v in info.items():
        print(f"{k:24s} {v}")
