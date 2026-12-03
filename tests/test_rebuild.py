"""Synthetic round trip: 10-slice PET grid, SEG frames only at slices 2 and 8."""
import datetime as dt

import highdicom as hd
import numpy as np
import pytest
from pydicom.dataset import FileDataset, FileMetaDataset
from pydicom.uid import ExplicitVRLittleEndian, PositronEmissionTomographyImageStorage, generate_uid

from src.rebuild_mask import PetGrid, place_frames, read_pet_grid, rebuild_on_pet_grid

N, R, C = 10, 16, 16
SPACING = (2.0, 2.0)
DZ = 3.0


def _write_pet_series(folder, shuffle=True):
    study, series, frame_ref = generate_uid(), generate_uid(), generate_uid()
    datasets = []
    for k in range(N):
        meta = FileMetaDataset()
        meta.MediaStorageSOPClassUID = PositronEmissionTomographyImageStorage
        meta.MediaStorageSOPInstanceUID = generate_uid()
        meta.TransferSyntaxUID = ExplicitVRLittleEndian
        ds = FileDataset(None, {}, file_meta=meta, preamble=b"\0" * 128)
        ds.SOPClassUID = meta.MediaStorageSOPClassUID
        ds.SOPInstanceUID = meta.MediaStorageSOPInstanceUID
        ds.StudyInstanceUID, ds.SeriesInstanceUID, ds.FrameOfReferenceUID = study, series, frame_ref
        ds.Modality = "PT"
        ds.PatientID, ds.PatientName, ds.PatientBirthDate, ds.PatientSex = "TEST", "Test^Pt", "", "O"
        ds.StudyID, ds.AccessionNumber, ds.ReferringPhysicianName = "1", "", ""
        ds.StudyDate, ds.StudyTime = dt.date.today().strftime("%Y%m%d"), "000000"
        ds.SeriesNumber, ds.InstanceNumber = 1, k + 1
        ds.Rows, ds.Columns = R, C
        ds.PixelSpacing = list(SPACING)
        ds.SliceThickness = DZ
        ds.ImageOrientationPatient = [1, 0, 0, 0, 1, 0]
        ds.ImagePositionPatient = [0.0, 0.0, -100.0 + DZ * k]
        ds.SamplesPerPixel, ds.PhotometricInterpretation = 1, "MONOCHROME2"
        ds.BitsAllocated, ds.BitsStored, ds.HighBit, ds.PixelRepresentation = 16, 16, 15, 0
        ds.PixelData = np.zeros((R, C), np.uint16).tobytes()
        datasets.append(ds)
    order = np.random.default_rng(0).permutation(N) if shuffle else range(N)
    for i, k in enumerate(order):  # file names deliberately not in slice order
        datasets[k].save_as(folder / f"img{i:03d}.dcm", enforce_file_format=True)
    return datasets


def _write_seg(folder, pet):
    mask = np.zeros((N, R, C), bool)
    mask[2, 3:6, 3:6] = True
    mask[8, 10:12, 10:13] = True
    desc = hd.seg.SegmentDescription(
        segment_number=1, segment_label="lesion",
        segmented_property_category=hd.sr.CodedConcept("85756007", "SCT", "Tissue"),
        segmented_property_type=hd.sr.CodedConcept("108369006", "SCT", "Neoplasm"),
        algorithm_type=hd.seg.SegmentAlgorithmTypeValues.MANUAL,
    )
    seg = hd.seg.Segmentation(
        source_images=pet, pixel_array=mask, segmentation_type=hd.seg.SegmentationTypeValues.BINARY,
        segment_descriptions=[desc], series_instance_uid=generate_uid(), series_number=2,
        sop_instance_uid=generate_uid(), instance_number=1, manufacturer="test",
        manufacturer_model_name="test", software_versions="0", device_serial_number="0",
        omit_empty_frames=True,
    )
    path = folder / "seg.dcm"
    seg.save_as(path)
    return path, mask


def test_rebuild_restores_gaps(tmp_path):
    pet_dir = tmp_path / "PT"
    pet_dir.mkdir()
    pet = _write_pet_series(pet_dir)
    seg_path, truth = _write_seg(tmp_path, pet)

    mask, spacing, info = rebuild_on_pet_grid(seg_path, pet_dir)

    assert mask.shape == (N, R, C)
    assert spacing == pytest.approx((DZ, *SPACING))
    assert info["n_frames"] == 2  # empty frames were omitted from the SEG
    occupied = np.flatnonzero(mask.any(axis=(1, 2))).tolist()
    assert occupied == [2, 8]  # nothing in between
    assert np.array_equal(mask, truth)
    assert info["labeled_voxels"] == info["frame_pixel_sum"] == truth.sum()
    assert info["highdicom_agrees"] is True


def test_grid_sorted_by_position(tmp_path):
    _write_pet_series(tmp_path)
    g = read_pet_grid(tmp_path)
    assert np.all(np.diff(g.slice_positions) > 0)
    assert g.slice_spacing == pytest.approx(DZ)


def _grid():
    pos = np.array([[0, 0, DZ * k] for k in range(N)], float)
    return PetGrid(rows=4, cols=4, pixel_spacing=(1, 1), orientation=np.array([1, 0, 0, 0, 1, 0.0]),
                   normal=np.array([0, 0, 1.0]), positions=pos, sop_uids=[f"u{k}" for k in range(N)])


def test_place_by_position_fallback():
    frames = np.ones((2, 4, 4), bool)
    meta = [{"ref_uid": None, "ipp": np.array([0, 0, DZ * 2]), "segment": 1},
            {"ref_uid": None, "ipp": np.array([0, 0, DZ * 8]), "segment": 1}]
    mask, ks, how = place_frames(_grid(), frames, meta)
    assert ks == [2, 8] and how == ["position", "position"]
    assert np.flatnonzero(mask.any(axis=(1, 2))).tolist() == [2, 8]


def test_position_mismatch_raises():
    meta = [{"ref_uid": None, "ipp": np.array([0, 0, DZ * 2 + 0.5]), "segment": 1}]
    with pytest.raises(ValueError):
        place_frames(_grid(), np.ones((1, 4, 4), bool), meta)


def test_flipped_row_axis_realigns():
    # SEG stored with column direction (0,-1,0): its frame origin is the PET's last row.
    from src.rebuild_mask import align_inplane, inplane_flips

    g = _grid()  # 4x4 in-plane, 1 mm pixels, PET IOP (1,0,0, 0,1,0)
    seg_iop = np.array([1, 0, 0, 0, -1, 0.0])
    assert inplane_flips(seg_iop, g.orientation) == (True, False)
    frame = np.zeros((1, 4, 4), bool)
    frame[0, 0, 1] = True  # SEG row 0 == PET row 3
    meta = [{"ref_uid": None, "ipp": np.array([0, 3.0, DZ * 5]), "segment": 1}]
    f2, m2 = align_inplane(frame, meta, seg_iop, g, True, False)
    mask, ks, _ = place_frames(g, f2, m2)
    assert ks == [5] and mask[5, 3, 1] and mask.sum() == 1


def test_non_flip_orientation_rejected():
    from src.rebuild_mask import inplane_flips

    with pytest.raises(ValueError):
        inplane_flips([0, 1, 0, 1, 0, 0], [1, 0, 0, 0, 1, 0])
