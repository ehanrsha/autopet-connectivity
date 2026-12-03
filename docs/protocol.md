# Study protocol

**Status: FROZEN 2026-12-03** (git commit tagged `protocol-frozen`, made before the full-cohort
analysis was run). Any later change goes in the Changes log with its reason and whether it
was made after results were seen. Optional: timestamp this version on OSF.

## Question

On the same fixed expert lesion mask, how often does the choice of voxel connectivity
(6-neighbor vs 26-neighbor) change the number of lesion regions counted per patient?

## Data

- FDG-PET-CT-Lesions (autoPET) reference lesion masks, stored as DICOM SEG in NCI Imaging
  Data Commons (IDC collection `fdg_pet_ct_lesions`, source DOI 10.7937/gkr0-xv29).
- Each mask is placed on its study's original PET grid (the PET series the SEG references).
- IDC metadata at setup (idc-index-data 25.0.5): 900 patients, 1,014 studies; every study has
  exactly one SEG, one PET and one CT series. TCIA diagnosis by study: 513 NEGATIVE,
  188 MELANOMA, 168 LUNG_CANCER, 145 LYMPHOMA. No study has a missing StudyDate.

## Cohort

Selection runs in this order, and every study or patient dropped at any step is logged with
its reason in `results/exclusions.csv`:

1. **Mask positivity (all 1,014 studies).** Every SEG in the collection is read, including
   studies labeled NEGATIVE. A study is *mask-positive* if its SEG has at least 1 labeled
   voxel. Positivity is defined by the mask, not by the TCIA diagnosis label, because the mask
   is the object under study. Disagreements (NEGATIVE label with labeled voxels, or cancer
   label with an empty mask) are counted and reported in a table; a mask-positive study with
   a NEGATIVE label stays eligible and its cancer type is reported as "label NEGATIVE".
2. **Placeability.** A mask-positive study is eligible only if its SEG can be placed on its
   own PET grid without resampling: same matrix size and pixel spacing, orientation equal or
   an exact axis flip, and every frame matching a PET slice by referenced SOPInstanceUID or by
   position within 0.01 mm. This is decided from geometry alone. It covers the 4 studies whose
   SEG references the CT series: each is tried by physical position against the PET grid and
   is ineligible if it does not fit exactly. Masks are never resampled, because interpolation
   changes which voxels touch, which is the quantity being measured.
3. **One study per patient.** Among a patient's eligible studies: the earliest StudyDate; ties
   broken by the lowest StudyInstanceUID in string order. A study with a missing StudyDate
   ranks after all dated studies of the same patient, so a patient whose only eligible study is
   undated is still included. (No study had a missing date in IDC metadata at freeze.)
4. **QC.** The selected study goes through the QC checks below. A patient whose selected study
   fails QC is excluded; the next study is **not** substituted, so QC cannot steer selection.

Selection happens before any volume filtering and never uses region counts.

## Mask placement on the PET grid

Each SEG frame is put on the PET slice it references: by its referenced SOPInstanceUID if
present, otherwise by matching its ImagePositionPatient to the nearest PET slice position
(tolerance 0.01 mm; no match is an error and the study is excluded). PET slices with no SEG
frame stay empty, so gaps between lesions are kept.

In-plane orientation: many IDC SEGs in this collection store frames with the column
direction reversed relative to the PET (SEG ImageOrientationPatient `1,0,0,0,-1,0` vs PET
`1,0,0,0,1,0`), i.e. rows upside down with the frame origin at the PET's last row. When an
SEG axis is the exact negative of the PET axis, that axis is flipped and the flipped frame
origin must match the PET slice position within 0.01 mm; any other orientation difference
is an error. (Found at setup on the pilot: 14 of 21 pilot studies. A flip does not change
component counts, but it does change where the mask sits for QC and the NIfTI cross-check.
Confirmed by uptake: mean PET inside the flipped mask is far higher than inside the mirrored
one.)

QC checks for every study (failures are excluded and logged; a check is never changed to
make a study pass):

1. Rebuilt mask shape, spacing and orientation equal the PET's.
2. Labeled voxels in the rebuilt mask equal the sum of labeled pixels across stored frames.
3. Number of slices with any label equals the number of stored frames with any label
   (every SEG in this collection has one segment, so no overlap is expected).
4. Independent reconstruction: the mask equals highdicom's own source-grid reconstruction
   (`get_pixels_by_source_instance`) voxel for voxel.
5. External cross-check on 2 studies: voxel counts match the authors' NIfTI `SEG.nii.gz`
   (after matching orientation). Run once on two pilot studies; not a per-study exclusion rule.
6. Visual check of the mask MIP over the PET MIP on the pilot and on every patient whose
   count changes. As an automated per-study screen, mean PET inside the mask must exceed the
   median PET of the body (voxels above the 50th percentile); failures are flagged for visual
   review, not excluded automatically.

Checks 1–4 are automatic exclusion rules.

## Connectivity

`scipy.ndimage.label` with an explicit structuring element:

- Count A (6-neighbor): `scipy.ndimage.generate_binary_structure(3, 1)`
- Count B (26-neighbor): `scipy.ndimage.generate_binary_structure(3, 3)`

## Volume and filter

- Volume (mL) = voxel count × voxel volume (mm³) / 1000, using the physical PET spacing
  (in-plane PixelSpacing and the slice-to-slice distance).
- After labeling, components smaller than 1.0 mL are dropped under both rules. A component
  of exactly 1.0 mL is kept.
- Sensitivity analyses: 0 mL (no filter), 0.5 mL and 3.0 mL.

## Endpoints

- **Primary:** percentage of included patients whose retained component count differs between
  6- and 26-connectivity at 1.0 mL, with a 95% Clopper-Pearson interval. Patients with zero
  retained components are included in the denominator.
- **Secondary:** paired counts per patient; transitions among 0, 1 and ≥2 retained components;
  retained volume per rule; the primary endpoint repeated at 0, 0.5 and 3.0 mL.

## Checks

- Total labeled volume before filtering is identical under both rules.
- Before filtering, the 6-neighbor count is ≥ the 26-neighbor count.
- Note: after filtering, 26-connectivity can retain *more* regions than 6-connectivity
  (small pieces merge and cross the cutoff). This is reported either way.

## Pilot

20 randomly chosen positive patients (seed 2026), used for checks only. The pilot does not
change the endpoint.

We report the result regardless of its size.

## Analysis software

Python 3.12. Direct dependencies (`requirements.txt`): numpy 2.5.5, scipy 1.18.1,
pandas 3.1.2, pydicom 3.0.2, highdicom 0.29.0, idc-index 0.13.5 (idc-index-data 25.0.5),
SimpleITK 2.5.8, nibabel 5.5.0, matplotlib 3.11.2, statsmodels 0.15.0, pytest 9.2.0,
tqdm 4.70.1. Full environment in `requirements-lock.txt`.

## Changes log

| Date | Change | Reason | Before/after seeing results |
|---|---|---|---|
| 2026-12-02 | Added in-plane axis-flip rule to mask placement | SEG orientation found reversed vs PET in pilot SEGs; geometry fix, not an analysis choice | Before (pilot setup checks only) |
| 2026-12-03 | Resolved 3 open questions: mask-defined positivity over all 1,014 SEGs; placeability-by-geometry rule (covers CT-referencing SEGs, no resampling); undated studies rank last | Rules chosen on methodological grounds to keep the largest defensible cohort | Before (no full-cohort counts computed) |
| 2026-12-03 | QC: added highdicom reconstruction match as check 4 and an uptake screen; NIfTI cross-check limited to 2 studies | Make QC automatic and independent of our own placement code | Before |
| 2026-12-03 | Frozen | Analyst authorized the freeze; writing author to read and sign off | Before |
| 2026-12-03 | No rule changed. Added a post-hoc analysis (`src/posthoc.py`): primary endpoint with the 4 QC-check-4 exclusions (all CT-referencing SEGs) added back; and a test that the 11 uptake-flagged masks lie on zero-valued (blanked) PET. Primary result reported per protocol; post-hoc reported separately and labeled | Check 4 cannot be evaluated on PET instances for SEGs that reference the CT; uptake flags needed an explanation | After |
