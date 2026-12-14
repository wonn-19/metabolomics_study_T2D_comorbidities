# Data

No participant-level data are included in this repository. The plasma NMR data and clinical records
come from a human-participant study and are shared only under the conditions of the ethics approval
(Khon Kaen University Ethics Committee). They are available from the corresponding author on
reasonable request, subject to approval.

To run the scripts, place the files below in this folder with these names.

| File | Used by | Contents |
|---|---|---|
| `PHAI_4groups_PQN_ComBat.csv` | 04, 05, 05b, 06, 07 | One row per participant (n = 733): `Sample` (study code), `Label` (Healthy, DM, DM_HT, DM_CKD), then 38 metabolite features after PQN normalisation and ComBat batch correction |
| `clinicalIoT_cleaned_imputed_v3.xlsx` | 04 | Clinical data. Sheet `data_corrected_not_imputed` (measured values) with columns `CODE`, `Age`, `Sex` |
| `PHAI_medication_records.xlsx` | 07 | Sheets `Participant_meds` (`CODE`) and `Medication_long` (`CODE`, `Raw entry`, `Generic name`, `Class`, `Subclass`) |
| `R2_PQN_for_ML.csv`, `R3_PQN_for_ML.csv`, `clinical_ID_check.xlsx` | 01 | PQN-normalised metabolite tables for batch 1 (R2) and batch 2 (R3), and the group-label sheet (`ID`, `Group`) |
| `spectra/xal_R2.mat`, `spectra/xal_R3.mat`, `spectra/ppm_R2.mat`, `spectra/ppm_R3.mat` | 02, 03, 09 | Aligned spectra (`Xal`, spectra × points) and chemical-shift axes exported from the MATLAB processing pipeline |
| `spectra/Sample_sheet_1.xlsx`, `spectra/sample_info_448_R2.csv` | 03 | Run order and sample type (to locate the pooled QC spectra) |
| `excluded_samples_R2.txt` (optional) | 03 | Study codes, one per line, of samples listed in the batch 1 sample sheet that have no spectrum in `xal_R2.mat`; they are dropped so the sheet rows match the spectra |

Study codes (KK numbers) are pseudonymous; no names, national ID numbers, addresses or dates of birth
are used by any script.
