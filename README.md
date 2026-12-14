# Plasma ¹H NMR metabolomics of type 2 diabetes with hypertension or chronic kidney disease (Northeast Thailand)

Analysis code for the manuscript:

> * Plasma metabolic signatures in treated type 2 diabetes with hypertension and chronic kidney disease: ¹H NMR metabolomics in Northeast Thailand.* (submitted)

The study compared fasting plasma ¹H NMR profiles (600 MHz, CPMG; 38 metabolite features) of 733 adults:
healthy controls (n = 330), type 2 diabetes alone (DM, n = 199), diabetes with hypertension (DM_HT, n = 124)
and diabetes with chronic kidney disease (DM_CKD, n = 80).

## Repository layout

```
metabolomics-study/
├── README.md
├── LICENSE                 MIT licence for the code
├── requirements.txt        Python packages
├── data/                   input files go here (not included; see data/README.md)
├── scripts/
│   ├── config.py           shared paths and settings
│   ├── spectra_io.py       loads aligned spectra (.mat) exported from MATLAB
│   ├── 01_preprocessing.py
│   ├── 02_spectral_qc_linewidth.py
│   ├── 03_spectral_qc_pooled_cv.py
│   ├── 04_univariate_adjusted.py
│   ├── 05_pca_plsda_4groups.py
│   ├── 05b_pca_plsda_4groups_ropls.R
│   ├── 06_model_training.py
│   ├── 07_table1_medication.py
│   ├── 08_strobe_flow_diagram.py
│   └── 09_graphical_abstract.py
└── results/
    ├── figures/
    └── tables/
```

## What each script does

| Script | Manuscript item | Description |
|---|---|---|
| `01_preprocessing.py` | Methods: batch correction | Merges the PQN-normalised tables of batch 1 (R2) and batch 2 (R3), assigns group labels, and applies ComBat (log scale, group kept as a protected covariate) |
| `02_spectral_qc_linewidth.py` | Results: spectral quality | Linewidth (FWHM) of the α-glucose doublet in every spectrum |
| `03_spectral_qc_pooled_cv.py` | Results: spectral quality | Pooled-QC coefficients of variation for selected metabolite windows |
| `04_univariate_adjusted.py` | Main univariate results | Age- and sex-adjusted OLS (HC3 SEs) for each diabetic group vs healthy controls; BH-FDR per comparison |
| `05_pca_plsda_4groups.py`, `05b_…ropls.R` | Multivariate analysis | PCA and PLS-DA (log10, unit-variance scaling, 7-fold CV, permutation test, VIP). The published figures were made in MetaboAnalyst 6.0; these scripts are open-source equivalents |
| `06_model_training.py` | Classification | Random forest (500 trees, 5-fold CV) with bootstrap 95% CIs: diabetes vs controls with and without the glucose signals, each group vs controls, and the diabetic groups against one another |
| `07_table1_medication.py` | Table 1 (medication) | Drug-class counts from hospital medication records, with chi-square or exact tests |
| `08_strobe_flow_diagram.py` | Figure 1 | STROBE participant flow diagram |
| `09_graphical_abstract.py` | Graphical abstract | Graphical abstract (1328 × 531 px) |

Spectral processing before these scripts (phasing, baseline correction, referencing, alignment) was done in
TopSpin and MATLAB R2023a following the Imperial College London protocol, and metabolites were assigned with
Chenomx NMR Suite. Those steps are not part of this repository.

## How to run

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
# put the input files in data/ (see data/README.md), then:
cd scripts
python 04_univariate_adjusted.py
python 06_model_training.py
# ...run any other script the same way; outputs are written to results/
```

Each script is independent and can be run on its own once its input files are in `data/`. Random seeds are
fixed (`SEED = 42` in `config.py`), so results are reproducible.

## Expected key results

With the analysis dataset (n = 733), the scripts reproduce the main numbers reported in the manuscript:

- `04_univariate_adjusted.py`: 18, 12 and 12 features differ from controls (FDR < 0.05) in DM, DM_HT and DM_CKD;
  glucose, isoleucine, histidine and creatine differ in all three groups.
- `06_model_training.py`: diabetes vs controls AUC 0.88 (0.82 without the glucose signals).

## Data availability

Participant-level data are not included. See `data/README.md`.

## Licence

Code: MIT licence (see `LICENSE`).

## Contact

Questions about the code: please open an issue in this repository, or contact the corresponding author
(contact details in the published article).
