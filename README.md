# Does voxel connectivity change lesion counts on fixed FDG PET/CT reference masks? (autoPET / FDG-PET-CT-Lesions)

On the same expert tumor mask, we count connected regions with 6-neighbor (face) and
26-neighbor (face/edge/corner) connectivity, drop regions under 1 mL, and measure how often
the per-patient count differs. Data: the TCIA **FDG-PET-CT-Lesions** collection (autoPET),
served from NCI Imaging Data Commons (IDC) as DICOM SEG + PET, CC BY 4.0.

The study rules are frozen in [docs/protocol.md](docs/protocol.md) before results are looked at.

## Setup

Needs Python 3.11+ (developed on 3.12) and Git. About 3 GB of disk for the pilot,
about 60 GB for the full positive cohort (SEG + PET; CT is not used).

### Windows (PowerShell)

```powershell
py -3.12 -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
pytest
```

### macOS / Linux

```bash
python3.12 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
pytest
```

`requirements.txt` pins the direct dependencies; `requirements-lock.txt` pins the full
environment used for the paper.

## Workflow

| Step | Command | Output |
|---|---|---|
| Study list from IDC metadata (no image download) | `python -m src.study_table` | `results/study_table.csv` |
| Pick 20 pilot patients (seed 2026) | `python -m src.cohort` | `results/pilot_patients.csv` |
| Download pilot (2.4 GB) | `python -m src.download --pilot` (`--dry-run` for size) | `data/idc/<PatientID>/<StudyUID>/<SEG\|PT>/` |
| Pilot: rebuild, QC, counts, change pictures | `python -m src.pilot` | `results/pilot_*.csv`, `figures/pilot/` |
| QC pictures | `python -m src.check_masks --pilot` / `--changed` | `figures/qc/` |
| Download all SEGs + positive PET (~61 GB) | `python -m src.download --all --modalities SEG` then `--positive --modalities PT` | `data/idc/` |
| Full run (resumable, parallel) | `python -m src.run_all --workers 4` | `results/patient_counts.csv`, `exclusions.csv`, `qc_checks.csv`, `flow.csv` |
| Statistics | `python -m src.stats` | `results/summary.json`, `table1..3*.csv` |
| Figures | `python -m src.figures` | `figures/fig1_example`, `fig2_paired`, `flow_diagram` (PNG + PDF + CSV) |
| Post-hoc (not prespecified) | `python -m src.posthoc` | `results/posthoc.json` |
| NIfTI cross-check (2 studies) | `python -m src.nifti_crosscheck <PatientID> <StudyUID> <SEG.nii.gz> ...` | `results/nifti_crosscheck.csv` |

Masks are rebuilt on each study's PET grid with every stored SEG frame placed on its
referenced PET slice (empty slices restored). Many IDC SEGs in this collection store rows
reversed relative to the PET; `src/rebuild_mask.py` detects and corrects this and
re-verifies positions (see `docs/protocol.md`).

## Layout

```
data/        downloaded DICOM (gitignored)
src/         analysis code
tests/       pytest unit tests (synthetic data only)
notebooks/   exploration
results/     CSV / JSON outputs
figures/     figures (qc/ and pilot/ are gitignored)
docs/        protocol.md
```

## Data citation

Gatidis S, Kuestner T. A whole-body FDG-PET/CT dataset with manually annotated tumor lesions
(FDG-PET-CT-Lesions) [Dataset]. The Cancer Imaging Archive, 2022.
https://doi.org/10.7937/gkr0-xv29. Accessed via NCI Imaging Data Commons
(Fedorov et al.). Verify citation details before submission.
