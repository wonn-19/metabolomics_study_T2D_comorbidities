"""Shared paths and settings. Every script reads inputs from data/ and writes to results/."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
FIGURES = RESULTS / "figures"
TABLES = RESULTS / "tables"
for _p in (FIGURES, TABLES):
    _p.mkdir(parents=True, exist_ok=True)

# Input file names (see data/README.md)
METABOLITES_4GROUPS = DATA / "PHAI_4groups_PQN_ComBat.csv"      # Sample, Label, 38 metabolite features
CLINICAL = DATA / "clinicalIoT_cleaned_imputed_v3.xlsx"          # sheets: data_corrected_not_imputed, data_imputed
MEDICATION = DATA / "PHAI_medication_records.xlsx"               # sheets: Medication_long, Participant_meds

GROUPS = ["Healthy", "DM", "DM_HT", "DM_CKD"]
DIABETIC = ["DM", "DM_HT", "DM_CKD"]
GLUCOSE_SIGNALS = ["Glucose", "TMAO_3.26ppm_glucose_overlap"]   # removed in the "without glucose" models
SEED = 42
SF_MHZ = 600.13                                                   # spectrometer frequency
# NMR runs: R2 = batch 1, R3 = batch 2 (manuscript naming)
BATCH_NAME = {"R2": "batch 1", "R3": "batch 2"}


def read_id_list(path):
    """Read one study code per line (blank lines and lines starting with # are ignored)."""
    if not path.exists():
        return []
    lines = (ln.strip() for ln in path.read_text().splitlines())
    return [ln for ln in lines if ln and not ln.startswith("#")]


# Samples listed in the batch 1 (R2) sample sheet that have no spectrum in the exported matrix and must be
# dropped so the sheet rows line up with the spectra. Study codes are kept out of the public code: list them,
# one per line, in data/excluded_samples_R2.txt (not committed; see data/README.md).
EXCLUDED_R2 = read_id_list(DATA / "excluded_samples_R2.txt")
