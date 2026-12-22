# Data dictionary

All inputs live under `input/`, except the CIBERSORTx single-cell reference in `reference/kwok_2023/` (not distributed).
Derivation cohort = batch 1 (n = 325 sepsis cases with whole-blood RNA-seq). Validation cohort = batch 2 (n = 411 sepsis cases).
Sample columns in the count files are subject IDs.

## Cohort definition: `input/metadata.csv`

There is no separate cohort file. The cohorts are defined by the `analysis_cohort` column of `metadata.csv` (`derivation` or `validation`; blank for the 63 validation healthy controls, whose data are in the counts file but who are not analysed as patients), and the same file holds the file names that link the sequencing libraries to the patients (`plasma_dnaseq_filename`, `paxgene_rnaseq_filename`). Derivation: 361 patients (325 cases + 36 healthy controls); validation: 411 cases (plus 63 healthy controls with a blank value). See the `metadata.csv` row below. `cohort_setup.R` reads it for every script, and `microbial_analysis_derivation.Rmd` uses it to restrict the plasma libraries.

## Derivation cohort, batch 1: `input/`

| File | Contents | Size | Read by |
|---|---|---|---|
| `processed_counts_derivation.csv` | Filtered whole-blood gene counts. Columns: row index, `gene_name`, then one column per sample. | 36,819 genes x 361 samples (325 cases + 36 healthy controls; controls not used in any analysis) | steps 1, 3, 5, 6 |
| `CIBERSORTx_Job_Results_Kwok_sc_ref_mortality.csv` | Result of the CIBERSORTx web job on the 325-patient mixture file: `Mixture` (subject ID), 23 cell-type proportions, `P-value`, `Correlation`, `RMSE`. | 325 rows x 27 columns | step 3 |

## Validation cohort, batch 2: `input/`

| File | Contents | Size | Read by |
|---|---|---|---|
| `processed_counts_validation.csv` | Filtered whole-blood gene counts, validation cohort. | 36,819 genes x 474 samples (411 cases + 63 healthy controls; controls not used in any analysis) | steps 1, 6 |

`cohort_setup.R` checks on every run that no validation subject is in the derivation list, and the scripts that load batch 2 data call `assert_not_derivation()` on the IDs they read.

## Shared inputs: `input/`

These files contain subjects from both batches; each script restricts them to its cohort.

| File | Contents | Size | Read by |
|---|---|---|---|
| `metadata.csv` | Clinical export (REDCap), reduced to the 14 columns the scripts use, plus the cohort assignment and sequencing file names: `record_id`, `subject_id`, `sex`, `age_calc` (age in months), `malnut_mod_sev`, `case_control`, `steroids`, `mort_inhosp` ("Died" / survived), `plasma_batch`, `qsofa` (age-adjusted qSOFA, 0-3, available for every sepsis case; the values are those used in Table 1), `analysis_cohort` ("derivation" or "validation": the cohort used in the analyses; blank for the 63 validation healthy controls), `plasma_dnaseq_filename` (plasma DNA-seq library name plus CZID job number; blank if the patient has no plasma library; also filled for healthy controls), `paxgene_rnaseq_filename` (whole-blood RNA-seq library) and `blood_culture_organisms` (blood culture organisms, several separated by "; ", blank = none reported; 36 patients, 38 organism results; used in step 4 for the mNGS-or-culture bacterial pathogen definition). Plasma protein concentrations are in the two files below. | 835 rows x 14 columns (736 sepsis cases + 99 healthy controls; only patients in the gene counts files) | steps 2, 4, 6 |
| `plasma_biomarkers_derivation.csv` | Raw plasma protein concentrations (pg/mL) of the derivation cases with protein data: `subject_id`, `il6`, `il8`, `ang2`, `tnfr1`, `proc`, `il10`, `il1ra`, `icam1`, `trem1`, `rage`. Blank = not measured (7 missing values in total). | 323 rows x 11 columns | steps 2, 6 |
| `plasma_sTREM1_validation.csv` | Raw plasma sTREM1 (`trem1`, pg/mL) of the validation cases that have a value: `subject_id`, `trem1`. Used only to test the sTREM1 classifier in the validation cohort. | 409 rows x 2 columns | step 6 |
| `plasma_sample_derivation.csv` | Plasma DNA-seq libraries of the analysed patients and controls: `sample_name`, `subject_id`, `sample_type` (sepsis case, healthy control, water control), `total_ercc_reads` (ERCC spike-in reads of the library, used to convert read counts to mass) and `water_control` (Yes/No). The 44 water controls are used to fit the background correction and the 33 healthy controls are the reference for the bacterial z-score. The libraries of the 16 derivation patients left out of the plasma analyses are not included. | 386 rows x 5 columns (309 cases + 33 healthy controls + 44 water controls) | step 4 |
| `whole_blood_sample_derivation.csv` | Whole-blood RNA-seq libraries of the derivation cohort: `sample_name`, `subject_id`, `sample_type`, `total_ercc_reads` and `taxon_report_available` (yes if the library has a CZID taxon report). | 377 rows x 5 columns (325 cases + 36 healthy controls + 16 water controls) | step 4 |
| `whole_blood_sample_validation.csv` | Whole-blood RNA-seq libraries of the validation cohort: `sample_name`, `subject_id`, `sample_type`. | 486 rows x 3 columns (411 cases + 63 healthy controls + 12 water controls) | list only, not read by code |
| `wholeblood_RNAseq_mNGS_NBM_derivation.csv.gz` | Background-corrected whole-blood RNA-seq detections of the batch 1 samples: one row per taxon per sample, with the CZID abundance metrics and taxon metadata, `expected_bg_count`, `p_val` and `p_adj` (BH within sample). See the README (step 4) for how it was made and which thresholds each analysis applies. | 39 columns | step 4 |
| `plasma_DNAseq_mNGS_NBM.csv.gz` | The same for plasma DNA-seq (derivation cohort, the 309 patients and the water controls; genus pre-filter applied). | 39 columns | step 4 |
| `plasma_DNAseq_mNGS_prefiltering_list.csv` | Genera to exclude and the species to retain within them. | 49 rows x 2 columns | step 4 |
| `PSFI_plasmaDNA_bacteria_RBM_include_list.xlsx` | Taxon include list for the rules-based model, bacteria. | | step 4 |
| `CZID_virus_list.csv` | CZID viral pathogens used to call reportable viruses: `Pathogen`, `Tax ID`. | 7.9 KB | step 4 |

## External cohorts: `input/`

| File | Contents | Read by |
|---|---|---|
| `EARLI_host_counts/EARLI_2019.csv`, `EARLI_2025.csv` | EARLI adult sepsis whole-blood RNA-seq counts (gene index, `gene_name`, one column per sample). **Not distributed**; step 8 skips if absent. | step 8 |
| `EARLI_host_counts/earli_rnaseqmetadata.csv` | EARLI metadata: `sample_name`, `barcode`, `earlistudyid`, `age`, `gender`, `sepsis_clinical_judgement`, `sepsis_cat_chaz`, `exit_reason`. **Not distributed**; step 8 skips if absent. | step 8 |
| `GSE66099/Data Sheet 1.xlsx` | Published differential expression results of the independent US pediatric septic shock cohort (Banerjee et al. 2021, GEO GSE66099). | step 7 |

## Reference: `reference/`

| File | Contents | Read by |
|---|---|---|
| `kwok_2023/` | Whole-blood single-cell reference (Kwok et al. 2023: counts `.mtx`, barcodes, features, cell metadata). Not distributed; obtain from the original publication. | step 3 section 1 |

## Not inputs

Files in `output/results/` and `output/figures/` are generated by the scripts. For example `bacteria_sdi_dominance_pathogen_mass.csv` and the `plasma_DNAseq_mNGS_*_pathogens.csv` tables are written by step 4 and read by later steps from `output/results/`.

## Files not included in the repository

`psfi_decontam_25952/` (plasma DNA-seq CZID taxon reports, 546 files) and `seq173_tanzania_psfi_rnaseq_novaseq_17773/` (whole-blood RNA-seq CZID taxon reports, 868 files), from which the two background-corrected tables were made; the single-cell reference files in `reference/kwok_2023/` (step 3). The full CZID sample overviews (read counts and sequencing QC per library) are not released; the two derivation sample tables in `input/` keep the columns that step 4 uses.

## Notes on specific source-data tables

- `derivation_wholeblood_rnaseq_mngs_virus_or_fig2G_panel2.csv` (Fig 2G statistics) lists every virus tested, including Human immunodeficiency virus 1 (OR 10.2, 95% CI 1.41-115). HIV-1 is drawn in Fig 2G as an arrow from the lower CI limit, because its upper CI limit (115) is beyond the axis; the column `ci_beyond_axis` marks it (TRUE). The row is kept in the source data.
- In Fig 2E, 2F and 2G the organisms are ordered along the axis by the mean of their `prop_detected` values in the `_panel1` table, from lowest to highest (R: `reorder(name, prop_detected)`); the `_panel2` statistics tables use the same order.
- `gsea_plot_earli_fig5D_panel1.csv` and `gsea_plot_banerjee_suppfig4_panel1.csv` include `pathway_label` (label shown in the figure) and `category` (colour/fill group), as does the Fig 5C table.
- EARLI cohort metadata and gene counts are not distributed; only EARLI-derived results (e.g. Fig 5D) are included.
