# Bridging Attrition, Recalls, and Surveillance Gaps in FDA Oncology Companion Diagnostics

Reproducible Python and R analysis scripts, GLMM concordance and Andersen-Gill recurrent recall survival cross-verification code, figure-generation scripts, and frozen aggregate regulatory summary tables auditing FDA-authorized pan-cancer companion diagnostics across openFDA PMA, recall, and MAUDE databases, PMC open-access validation studies, UK MHRA, and Health Canada advisories.

## Contents

### `code/`
- `code/01_download_full_data.py`
- `code/01b_download_ivd_baseline_pmc_ctgov.py`
- `code/01c_refresh_mhra_hc_and_p150025.py`
- `code/02_analyze_p10.py`
- `code/02b_r_p10_crossverify.R`
- `code/04_make_figures.py`

### `results/`
- `results/master_results.json`
- `results/p10_concordance_table.csv`
- `results/p10_ivd_baseline_inputs.json`
- `results/p10_maude_adjudication.csv`
- `results/p10_pma_64_ledger.csv`
- `results/p10_qns_itt_pairs.csv`
- `results/p10_recall_adjudication.csv`
- `results/p10_recall_excluded_non_oncology.csv`
- `results/p10_recall_first_event.csv`
- `results/p10_recall_pma_linkage.csv`
- `results/p10_recall_survival_ag.csv`
- `results/p10_recall_taxonomy_crosstab.csv`
- `results/pma_withdrawal_dates_fda.json`
- `results/profound_p200016_table23_input.json`
- `results/r_crossverify_p10.json`

### `environment/`
- `environment/python_environment.txt`
- `environment/r_session_info.txt`
- `environment/manifest_sha256.json`

## Reproduction

1. Install the Python (3.10) and R (4.5.3) package dependencies recorded in `environment/python_environment.txt` and `environment/r_session_info.txt`.
2. Run the data acquisition script(s) (`code/01*.py`) to retrieve the open-access public datasets from their authoritative upstream portals.
3. Execute the primary analytical script(s) (`code/02*.py`) and independent R cross-verification script(s) (`code/02*.R`) to regenerate the aggregate summary outputs in `results/`.
4. Execute the publication figure script(s) (`code/04*.py`) to reproduce the vector figures.
5. Verify file integrity of all scripts and frozen summary outputs against `environment/manifest_sha256.json`.
