# Plasma Test Yield in PROfound and Recalls of FDA-Approved Oncology Companion Diagnostics

Reproducible Python (3.10) and R (4.5.3) analysis scripts (39 of 39 deterministic cross-verification parity), hierarchical GLMM concordance and independent patient-level clinical-bridging models, withdrawal-censored 64-PMA and deduplicated 58-product commercial-kit recall survival firewalls, three-tier software attribution scripts, pure-vector figure scripts, and frozen aggregate regulatory summary tables auditing FDA-authorized pan-cancer companion diagnostics across openFDA PMA, 510(k)/De Novo, Recall, Device Enforcement, and MAUDE databases (14 core codes plus Class III MSI code SFL sensitivity), PMC open-access validation studies, UK MHRA Field Safety Notices, and Health Canada recalls.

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
- `results/p10_pma_64_contemp_2017_2026.csv`
- `results/p10_pma_64_ledger.csv`
- `results/p10_product_58_ledger.csv`
- `results/p10_product_58_survival_ag.csv`
- `results/p10_qns_itt_pairs.csv`
- `results/p10_recall_adjudication.csv`
- `results/p10_recall_excluded_non_oncology.csv`
- `results/p10_recall_first_event.csv`
- `results/p10_recall_pma_linkage.csv`
- `results/p10_recall_survival_ag.csv`
- `results/p10_recall_taxonomy_crosstab.csv`
- `results/p10_sfl_sensitivity_inputs.json`
- `results/pma_withdrawal_dates_fda.json`
- `results/profound_p200016_table23_input.json`
- `results/r_crossverify_p10.json`

### `environment/`
- `environment/python_environment.txt`
- `environment/r_session_info.txt`
- `environment/manifest_sha256.json`

## Reproduction

1. Install the Python (3.10) and R (4.5.3) package dependencies recorded in `environment/python_environment.txt` and `environment/r_session_info.txt`.
2. Run the data acquisition scripts (`code/01*.py`) to retrieve the open-access public datasets from their authoritative upstream portals.
3. Execute the primary analytical script (`code/02_analyze_p10.py`), which invokes the independent R cross-verification script (`code/02b_r_p10_crossverify.R`) to regenerate all summary outputs in `results/` and verify 39 of 39 exact Python–R parity.
4. Execute the publication figure script (`code/04_make_figures.py`) to reproduce the vector figures.
5. Verify file integrity of all scripts and frozen summary outputs against `environment/manifest_sha256.json`.
