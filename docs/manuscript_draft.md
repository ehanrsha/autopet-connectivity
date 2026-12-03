# Does voxel connectivity change lesion counts on fixed FDG PET/CT reference masks?

*Draft Materials & Methods and Results (Step 7a). Every number is tagged with its source
file; numbers in Results are filled in from `results/` after the full run. Citations are
`[CITE: topic]` placeholders. Teammate: Introduction, Discussion and Abstract still to write.*

## Materials and Methods

### Data

We used the FDG-PET-CT-Lesions collection (autoPET) [CITE: Gatidis 2022 dataset paper;
TCIA data citation DOI 10.7937/gkr0-xv29], accessed through NCI Imaging Data Commons
(IDC; idc-index 0.13.5, IDC data release v25) [CITE: IDC]. The collection contains
whole-body FDG PET/CT studies of patients with lymphoma, melanoma or non-small-cell lung
cancer and negative controls, acquired on Siemens Biograph mCT PET/CT (DICOM
ManufacturerModelName Biograph128_mCT in 897 PET series, SOMATOM Definition AS_mCT in 114,
Biograph128 in 3 [IDC index query; confirm "single scanner" wording against the dataset
paper]), with malignant lesions manually segmented on PET by a single reader. In IDC each
study has one PET series, one CT series and one DICOM Segmentation (SEG) object holding the
reference lesion mask, generated with dcmqi [CITE: dcmqi] [study_table.csv]. The imaging data are licensed CC BY 4.0. The
study used only public, de-identified data with no patient contact [CITE: IRB note if
required].

### Cohort selection

The analysis protocol, including cohort rules, endpoints and checks, was written and
committed to a public repository (git tag `protocol-frozen`) before any full-cohort result
was computed; it was not changed afterwards [docs/protocol.md].

All SEG objects in the collection were read and a study was called mask-positive if its
mask contained at least one labeled voxel; positivity was defined by the mask rather than by
the diagnosis label, since the mask is the object under study [seg_scan.csv]. A
mask-positive study was eligible only if its mask could be placed on that study's own PET
grid without resampling (identical matrix and pixel spacing, identical or exactly reversed
in-plane axes, and every stored frame matching a PET slice). For each patient we selected
the earliest eligible study by StudyDate, breaking ties by the lowest StudyInstanceUID. A
patient whose selected study failed quality control (below) was excluded without
substituting another study. Selection never used lesion volumes or region counts.

### Reconstruction of the masks on the PET grid

DICOM SEG objects may omit frames that contain no lesion, so stacking the stored frames
directly can bring distant lesions into contact. We therefore placed every stored SEG frame
on the PET slice it references: by the referenced SOPInstanceUID in the frame's derivation
sequence, checked against the frame's ImagePositionPatient (tolerance 0.01 mm), or, when no
reference was present, by matching ImagePositionPatient to the nearest PET slice position
within 0.01 mm. PET slices without a stored frame were left empty. PET slices were ordered
by their position along the slice normal. In a subset of SEG objects the in-plane column
direction was stored reversed relative to the PET (ImageOrientationPatient 1,0,0,0,−1,0
versus 1,0,0,0,1,0); in these the frame rows were reversed and the frame origin re-verified
against the PET slice origin within 0.01 mm. Any other geometric mismatch made a study
ineligible.

### Quality control

For every selected study we required that: (1) the reconstructed mask had the same shape,
spacing, orientation and origin as the PET volume read independently with SimpleITK;
(2) the number of labeled voxels equaled the number of labeled pixels across stored frames;
(3) the number of PET slices containing a label equaled the number of non-empty stored
frames; and (4) the mask was identical, voxel for voxel, to highdicom's own reconstruction
on the source PET instances [qc_checks.csv]. As a screen, mean PET activity inside the
mask was compared with the median activity of body voxels; studies at or below that level
were flagged for visual review. Overlays of mask and PET maximum-intensity projections were
inspected for a 20-patient pilot (random sample, seed 2026) and for every patient whose
count changed. [NIfTI cross-check on two studies: report here if completed,
results/nifti_crosscheck.csv.]

### Connected-component analysis

Each mask was labeled with `scipy.ndimage.label` (SciPy 1.18.1) using an explicit
structuring element: face connectivity (6-neighborhood;
`generate_binary_structure(3, 1)`) and full connectivity including edges and corners
(26-neighborhood; `generate_binary_structure(3, 3)`). Component volume was the voxel count
multiplied by the voxel volume from the PET pixel spacing and slice-to-slice distance.
After labeling, components smaller than 1.0 mL were removed under both rules (a component of
exactly 1.0 mL was kept); sensitivity analyses used 0 (no filter), 0.5 and 3.0 mL. Two
invariants were verified for every patient: identical total labeled volume under both rules
before filtering, and a pre-filter 6-neighborhood count at least as large as the
26-neighborhood count [summary.json: checks].

### Endpoints and statistics

The primary endpoint was the proportion of analysed patients whose retained component count
at 1.0 mL differed between the two rules, with a 95% Clopper–Pearson interval (statsmodels
0.15.0, `proportion_confint`, method "beta"). Patients with zero retained components were
included in the denominator. Secondary endpoints were the same proportion at 0, 0.5 and
3.0 mL, the cross-tabulation of patients by retained count category (0, 1, ≥2) under each
rule, and retained volume per rule (median, interquartile range). Analyses used Python 3.12;
all code and exact package versions are available at [repository URL / Zenodo DOI].

## Results

*Full run 2026-12-03. Every number below is copied from the file named in brackets.*

### Cohort

The collection held 1,014 studies from 900 patients. All 513 studies labeled NEGATIVE had an
empty mask and all 501 studies with a cancer diagnosis had at least one labeled voxel, so
mask positivity and diagnosis label agreed completely [table_s1_label_vs_mask.csv]. The 501
mask-positive studies came from 489 patients; every one could be placed on its PET grid
without resampling, so one study was selected for each of the 489 patients [flow.csv]. Four
patients were excluded at QC, all for check 4 (highdicom reconstruction); in all four the SEG
referenced the CT series instead of the PET and had been placed by slice position
[exclusions.csv, qc_checks.csv]. The analysed cohort was 485 patients: 168 with lung
cancer, 176 with melanoma and 141 with lymphoma; median age 62 years (IQR 52–73); 201 female
and 280 male (sex not recorded for 4) [table1_cohort.csv; patient_counts.csv] (Figure 3, Table 1).
Median total lesion volume was 99.4 mL (IQR 22.0–260.5) [summary.json: total_volume_ml].

### Quality control

All 485 analysed masks passed QC checks 1–4. In 317 of the 489 selected studies the SEG
stored rows in reverse order relative to the PET and was realigned as described
[qc_checks.csv: flip_rows]. The uptake screen flagged 11 masks [summary.json:
checks.uptake_flags]. Every voxel of each flagged mask lay on PET voxels with a value of
exactly zero [posthoc.json: uptake_flags]; in the flagged studies reviewed, the PET had been
set to zero over the head and neck region and the mask sat in a plausible position there
[figures/qc/; authors to confirm all 11 visually]. Flagged masks were kept, as prespecified. Both invariants held for
every patient: total labeled volume was identical under both rules, and the pre-filter
6-neighborhood count was never lower than the 26-neighborhood count [summary.json: checks].

### Primary endpoint

At the 1.0 mL filter, the number of retained regions differed between 6- and
26-connectivity in **69 of 485 patients (14.2%; 95% CI 11.2–17.7%)**
[summary.json: primary]. In 64 of these 69 patients 26-connectivity gave fewer regions
(adjacent 6-components joined by an edge or corner contact); in 5 it gave more, because
6-components individually below 1 mL were joined into one component of at least 1 mL
[summary.json: primary.n_26_fewer, n_26_more]. Among the 69 patients, the absolute
difference was 1 region in 49, 2 in 12, 3 in 3, and 4, 7, 9, 9 and 17 in one patient each
[patient_counts.csv; table2: median_abs_diff_among_changed = 1]. Over the cohort, 4,321
regions were retained under 6-connectivity and 4,203 under 26-connectivity [table2]. Figure 1
shows an example of a corner contact joining two regions (185.1 and 64.7 mL); Figure 2 shows
the paired counts.

### Secondary endpoints

The proportion of patients whose count changed fell as the filter rose: 43.9% (213/485; 95% CI
39.5–48.5%) with no filter, 17.5% (85/485; 14.3–21.2%) at 0.5 mL, 14.2% at 1.0 mL and 9.1%
(44/485; 6.7–12.0%) at 3.0 mL (Table 2) [table2_changed_by_threshold.csv]. No patient moved
between the count categories 0, 1 and ≥2 regions at 1.0 mL: 14 patients had no retained
region, 92 had one and 379 had two or more under both rules (Table 3)
[table3_transitions_1ml.csv]. Median retained volume at 1.0 mL was 99.2 mL (IQR 21.7–250.3)
under both rules [summary.json: retained_volume_ml_1ml]. By diagnosis, counts changed in
31 of 141 patients with lymphoma, 19 of 168 with lung cancer and 19 of 176 with melanoma
[table1_cohort.csv: n_changed_1ml] (descriptive only; not a prespecified comparison).

### Post-hoc analysis (not prespecified)

Adding back the 4 patients excluded at QC check 4 gave 71 of 489 patients with a changed
count (14.5%; 95% CI 11.5–18.0%) [posthoc.json].

## Limitations (for the Discussion)

- Single PET/CT system and a single reader's masks; results may differ for other scanners,
  voxel sizes or annotation styles.
- Mixed cancer types; subgroup numbers are small.
- A "region" describes the digital mask; regions that touch may be separate tumors, and
  separate regions may belong to one tumor.
- The 1 mL cutoff is a research convention, not a clinical threshold.
- The 4 SEGs that reference the CT were excluded by a prespecified QC rule that could not
  evaluate them; including them did not change the result (post-hoc).
- In some studies the PET is zero over the head and neck; masks there cannot be checked
  against PET uptake (11 flagged), though connectivity counts do not depend on PET values.
- The NIfTI cross-check against the authors' release [was / was not] completed.
