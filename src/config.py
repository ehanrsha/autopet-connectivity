"""Fixed study settings. Change only via the Changes log in docs/protocol.md."""
from pathlib import Path

RANDOM_SEED = 2026
MIN_VOLUME_ML = 1.0
SENSITIVITY_VOLUMES_ML = [0.0, 0.5, 3.0]
ALL_THRESHOLDS_ML = sorted({0.0, 0.5, MIN_VOLUME_ML, 3.0})
CONNECTIVITIES = (6, 26)
N_PILOT_PATIENTS = 20

# IDC identifiers
COLLECTION_ID = "fdg_pet_ct_lesions"

# Tolerance (mm) when matching a SEG frame to a PET slice by position
POSITION_TOL_MM = 0.01

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
IDC_DIR = DATA_DIR / "idc"
RESULTS_DIR = ROOT / "results"
FIGURES_DIR = ROOT / "figures"
DOCS_DIR = ROOT / "docs"

STUDY_TABLE = RESULTS_DIR / "study_table.csv"
PILOT_PATIENTS = RESULTS_DIR / "pilot_patients.csv"
