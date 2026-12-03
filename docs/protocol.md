# Study protocol

**Status: DRAFT — not yet frozen.** The writing author reviews this, resolves every
OPEN QUESTION, and records the freeze date in the Changes log before any study-wide results
are looked at. Optional: timestamp the frozen version on OSF.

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

- One positive study per patient: the earliest StudyDate among that patient's studies whose
  mask has at least 1 labeled voxel.
- Ties (same StudyDate) are broken by the lowest StudyInstanceUID in string order.
- Studies with a missing StudyDate: **OPEN QUESTION.** (None found in the IDC metadata at
  setup; the rule is still needed in case of a data revision.)
- Selection happens before any volume filtering.
- Every exclusion is logged with its reason in `results/exclusions.csv`.
- **OPEN QUESTION:** "Positive" is defined by the mask (at least 1 labeled voxel), not by the
  TCIA diagnosis label. Should studies labeled NEGATIVE be checked for labeled voxels too,
  and how are disagreements between label and mask reported?
- **OPEN QUESTION:** In 4 studies the SEG references the CT series instead of the PET series
  (`flags = SEG_not_on_PET` in `results/study_table.csv`). Exclude them, or place them on the
  PET grid by physical position? The rule must be chosen before results are seen.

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
   (unless overlapping frames are expected).
4. For 2 studies, voxel counts match the authors' NIfTI `SEG.nii.gz` (after matching
   orientation).
5. Visual check: the mask MIP over the PET MIP lands on high-uptake areas.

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
