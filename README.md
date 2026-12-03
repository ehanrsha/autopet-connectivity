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
| Size estimate, then download | `python -m src.download --pilot --dry-run` / `--pilot` | `data/idc/<PatientID>/<StudyUID>/<SEG\|PT>/` |
| Rebuild masks on the PET grid | `python -m src.rebuild_mask <seg.dcm> <pet_dir>` | prints QC info |
| Count regions | `src/count_regions.py` (library) | |

Still to write (see the study plan): `src/check_masks.py` (QC figures), `src/pilot.py`,
the full run, statistics and `src/figures.py`.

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
