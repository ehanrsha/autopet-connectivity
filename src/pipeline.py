"""Per-study processing shared by the pilot and the full run.

process_study(): rebuild the mask on the PET grid, run the QC checks from docs/protocol.md,
and count regions for 6/26 connectivity at every threshold. Optionally saves the mask to
data/masks/ so figures can be made without re-reading DICOM.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pydicom
import SimpleITK as sitk

from src import config
from src.count_regions import count_regions
from src.rebuild_mask import read_pet_grid, rebuild_on_pet_grid

MASK_DIR = config.DATA_DIR / "masks"


def thr_tag(t: float) -> str:
    return f"{t:g}".replace(".", "p")


def study_dir(patient: str, study: str) -> Path:
    return config.IDC_DIR / patient / study


def seg_file(patient: str, study: str) -> Path:
    return next((study_dir(patient, study) / "SEG").glob("*.dcm"))


def seg_labeled_voxels(path) -> dict:
    """Cheap scan of one SEG: labeled pixel count and basic geometry (no PET needed)."""
    ds = pydicom.dcmread(path)
    px = np.asarray(ds.pixel_array)
    if px.ndim == 2:
        px = px[None]
    sfg = ds.SharedFunctionalGroupsSequence[0]
    iop = list(map(float, sfg.PlaneOrientationSequence[0].ImageOrientationPatient))
    return {
        "labeled_voxels": int((px > 0).sum()),
        "n_frames": int(px.shape[0]),
        "n_nonempty_frames": int((px.reshape(px.shape[0], -1) > 0).any(1).sum()),
        "n_segments": len(ds.SegmentSequence),
        "rows": int(ds.Rows), "cols": int(ds.Columns),
        "seg_iop": ",".join(f"{v:g}" for v in iop),
    }


def load_pet_volume(pet_dir, grid) -> tuple[np.ndarray, dict]:
    """Read the PET with SimpleITK (independent of our pydicom grid reader).

    Returns the volume in our (z ascending along normal, row, col) order plus the
    SimpleITK geometry, so QC check 1 compares two independent readers.
    """
    r = sitk.ImageSeriesReader()
    r.SetFileNames(r.GetGDCMSeriesFileNames(str(pet_dir)))
    img = r.Execute()
    vol = sitk.GetArrayFromImage(img).astype(np.float32)  # (z, y, x)
    origin = np.asarray(img.GetOrigin())
    if np.allclose(origin, grid.positions[-1], atol=0.01) and not np.allclose(origin, grid.positions[0], atol=0.01):
        vol = vol[::-1]
        origin = grid.positions[0]
    sp = img.GetSpacing()  # (x, y, z)
    geo = {
        "sitk_shape": vol.shape,
        "sitk_spacing_zyx": (sp[2], sp[1], sp[0]),
        "sitk_origin_matches": bool(np.allclose(origin, grid.positions[0], atol=0.01)),
        "sitk_direction": tuple(round(v, 4) for v in img.GetDirection()),
    }
    return vol, geo


def run_qc(mask, spacing, info, grid, pet_geo, pet_vol) -> dict:
    sh_ok = tuple(mask.shape) == tuple(pet_geo["sitk_shape"]) == tuple(grid.shape)
    sp_ok = np.allclose(spacing, pet_geo["sitk_spacing_zyx"], atol=1e-3)
    dirn = np.asarray(pet_geo["sitk_direction"]).reshape(3, 3)
    or_ok = (np.allclose(np.abs(dirn[:, 0]), np.abs(grid.orientation[:3]), atol=1e-4)
             and np.allclose(np.abs(dirn[:, 1]), np.abs(grid.orientation[3:]), atol=1e-4))
    q = {
        "qc1_geometry": bool(sh_ok and sp_ok and or_ok and pet_geo["sitk_origin_matches"]),
        "qc2_voxels_eq_frame_sum": info["labeled_voxels"] == info["frame_pixel_sum"],
        "qc3_slices_eq_frames": info["n_occupied_slices"] == info["n_nonempty_frames"],
        "qc4_highdicom_match": info["highdicom_agrees"] is True,
    }
    q["qc_pass"] = all(q.values())
    if pet_vol is not None and mask.any():
        body = pet_vol[pet_vol > np.percentile(pet_vol, 50)]
        ratio = float(pet_vol[mask].mean() / max(np.median(body), 1e-6))
        q["uptake_ratio"] = round(ratio, 2)
        q["uptake_flag"] = ratio <= 1.0
    else:
        q["uptake_ratio"], q["uptake_flag"] = None, None
    return q


def count_all(mask, spacing) -> dict:
    out = {}
    for c in config.CONNECTIVITIES:
        base = count_regions(mask, spacing, c, 0.0)
        out[f"n_pre_{c}"] = base["n_prefilter"]
        out[f"total_vol_{c}"] = base["total_volume_ml"]
        vols = np.asarray(base["component_volumes_ml"])
        for t in config.ALL_THRESHOLDS_ML:
            keep = vols >= t - 1e-9
            out[f"n_ret_{c}_t{thr_tag(t)}"] = int(keep.sum())
            out[f"vol_ret_{c}_t{thr_tag(t)}"] = float(vols[keep].sum())
    out["check_pre6_ge_pre26"] = out["n_pre_6"] >= out["n_pre_26"]
    out["check_total_vol_equal"] = bool(np.isclose(out["total_vol_6"], out["total_vol_26"], rtol=0, atol=1e-9))
    return out


def save_mask(patient, study, mask, spacing):
    MASK_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(MASK_DIR / f"{patient}_{study}.npz", bits=np.packbits(mask.ravel()),
                        shape=np.array(mask.shape), spacing=np.array(spacing))


def load_mask(patient, study):
    z = np.load(MASK_DIR / f"{patient}_{study}.npz")
    shape = tuple(z["shape"])
    m = np.unpackbits(z["bits"], count=int(np.prod(shape))).astype(bool).reshape(shape)
    return m, tuple(z["spacing"])


def try_rebuild(patient, study):
    """Placeability test: returns (mask, spacing, info, grid) or raises ValueError."""
    d = study_dir(patient, study)
    mask, spacing, info = rebuild_on_pet_grid(seg_file(patient, study), d / "PT")
    return mask, spacing, info, read_pet_grid(d / "PT")


def process_study(patient, study, with_pet=True, keep_mask=True, rebuilt=None) -> dict:
    mask, spacing, info, grid = rebuilt or try_rebuild(patient, study)
    pet_vol, geo = (load_pet_volume(study_dir(patient, study) / "PT", grid) if with_pet
                    else (None, {"sitk_shape": grid.shape, "sitk_spacing_zyx": grid.spacing_mm,
                                 "sitk_origin_matches": True,
                                 "sitk_direction": (*grid.orientation[:3], *grid.orientation[3:], *grid.normal)}))
    rec = {
        "PatientID": patient, "StudyInstanceUID": study,
        "shape": "x".join(map(str, mask.shape)),
        "spacing_z": spacing[0], "spacing_row": spacing[1], "spacing_col": spacing[2],
        "n_frames": info["n_frames"], "n_nonempty_frames": info["n_nonempty_frames"],
        "n_occupied_slices": info["n_occupied_slices"], "labeled_voxels": info["labeled_voxels"],
        "frame_pixel_sum": info["frame_pixel_sum"], "flip_rows": info["inplane_flips"]["rows"],
        "flip_cols": info["inplane_flips"]["cols"],
        "match_methods": ";".join(f"{k}:{v}" for k, v in sorted(info["match_methods"].items())),
        "warnings": " | ".join(info["warnings"]),
    }
    rec.update(run_qc(mask, spacing, info, grid, geo, pet_vol))
    rec.update(count_all(mask, spacing))
    if keep_mask:
        save_mask(patient, study, mask, spacing)
    return rec
