# PSFI mortality: multi-omic prediction of pediatric sepsis mortality

This repository contains the code for the manuscript on host (whole-blood RNA-seq, plasma protein) and microbial (plasma cell-free DNA mNGS, whole-blood RNA mNGS) features associated with in-hospital mortality in Tanzanian patients with sepsis (the PSFI cohort). The link to the manuscript will be added once it is published.

The input files used by the scripts are included in `input/`, except the EARLI input files and the raw CZID taxon reports (see "Data availability").

## Repository layout

* `code/`: the analysis scripts (steps 1-9) and helper scripts.
* `input/`: all input files read by the scripts (see `docs/data_dictionary.md`).
* `output/`: `output/figures/complete_figures/` holds the eight complete figure PDFs of the manuscript. Everything else in `output/` (result tables under `output/results/`, per-panel source data under `output/results/source_data/`, single-panel `.svg` and `.png` figures under `output/figures/`) is created when the scripts run.
* `source_data/Source_Data_All_Figures.xlsx`: the source data for all figures in one workbook.
* `docs/`: the data dictionary, the figure-to-script map and the R session information.
* `LICENSE` (MIT) and `.gitignore`.

In the code, the variable `data_dir` is the `input/` folder.

## Analysis cohort

All analyses start from a list of 325 derivation-cohort patients with host RNA-seq (269 survived, 56 died; batch 1). The validation cohort (batch 2, n = 411) is kept separate from the derivation cohort: `cohort_setup.R` checks on every run that the two subject lists do not overlap, and each script that loads batch 2 data checks that it contains no derivation subject.

`cohort_setup.R` defines the cohort (325 derivation cases, 411 validation cases). Every plasma DNA-seq analysis uses the same 309 derivation patients (256 survived, 53 died) who have a plasma sample in the analysis set (see below). It also sets the random seed (`set.seed(123)`) so that figures are identical on every run. Analyses that need their own seed (fgsea, PERMANOVA, cross-validated LASSO, single-cell sampling for CIBERSORTx) call `set.seed()` themselves.

**Why the plasma analyses use 309 of the 325 sepsis cases.** Plasma cell-free DNA analyses were restricted to the 309 of 325 derivation-cohort sepsis cases (256 survived, 53 died) with a plasma metagenomic sample and at least one bacterial read after negative-binomial background correction. The 16 sepsis cases left out have one of two reasons: 3 have no plasma DNA-seq data (2 samples failed at CZID and 1 sample was not collected), and 13 have plasma samples with no microbial reads left after negative-binomial background correction. The plasma analyses also had to be done in matched samples: every plasma panel (Fig 2A-F, Fig 3 and the Fisher tests) uses the same 309 sepsis cases, who all have both a whole-blood host RNA-seq sample and a plasma DNA-seq sample from the same patient, so the plasma, host and host-microbe results can be compared directly. The plasma scripts use the 309 sepsis cases in `input/plasma_sample_derivation.csv` and stop with an error if that count is not 309. Other analyses use other numbers: host RNA analyses (Fig 1A-B, 1D, 2G, Supp Fig 3B) use all 325 patients, plasma proteins (Fig 1C) use 323, and the classifiers (Fig 4) use 308 rather than 309, because one patient has no plasma biomarker (protein) data and the classifiers need genes, proteins and microbial features for every patient.

**Why the whole-blood analyses use 325 of 331 sepsis cases.** The derivation cohort had 331 sepsis cases with a whole-blood RNA-seq sample. For 6 of them the sample failed sequencing, so they have no gene counts and are not part of any analysis. The remaining 325 sepsis cases are the derivation cohort used throughout (`processed_counts_derivation.csv`, `metadata.csv`, and the whole-blood sample table; the count matrix and sample table also hold the 36 healthy controls).

**Why the validation analyses use 411 of 424 sepsis cases.** The validation cohort had 424 sepsis cases with a whole-blood RNA-seq sample. 13 of them are not part of any analysis: their sample failed sequencing or had too few gene counts (fewer than 1 million), so they are not in the 411 sepsis cases of the validation cohort (`processed_counts_validation.csv`, `metadata.csv`, and the validation sample table; the count matrix and sample table also hold the 63 healthy controls).

## Code

The scripts are in `code/`. `cohort_setup.R` is sourced by every script and does not need to be run on its own. Input paths are relative to `input/`, except the `reference/` folder (CIBERSORTx single-cell reference only), which sits next to `code/` (see "Instructions" and `docs/data_dictionary.md` for every file, its contents and which script reads it). Derivation (batch 1) files, validation (batch 2) files and files shared by both are all in `input/`; the file names say which cohort a file belongs to.

**`mortality_analysis.Rmd`** (step 1) runs host differential expression with limma-voom (adjusted for age, sex, malnutrition) and Reactome GSEA with fgsea, and makes Fig 1A (volcano plot) and Fig 1B (GSEA bar plot, plus a version with cleaned pathway names and a hand-drawn legend). It repeats the analysis in the validation cohort (GSEA, Fig 5C). Inputs:

* `processed_counts_derivation.csv`: filtered whole-blood gene counts, derivation cohort. The file holds the 325 cases plus 36 healthy controls (361 samples); the controls are not used in any analysis here, and each script prints a note to that effect. The clinical variables of these samples come from `metadata.csv`, not from a separate metadata file.
* `processed_counts_validation.csv`: the same for the temporally enrolled validation cohort: the 411 cases plus 63 healthy controls (474 samples), with the controls again not used.
* `metadata.csv`: also defines the cohorts; see its description below. It has no separate cohort file.
* `plasma_sample_derivation.csv`, `whole_blood_sample_derivation.csv`, `whole_blood_sample_validation.csv`: the sequenced samples of the analysed patients and of the controls, with columns `sample_name`, `subject_id` and `sample_type` (sepsis case, healthy control or water control; water controls have no subject). Plasma: 309 sepsis cases, 33 healthy controls and 44 water controls. Whole-blood derivation: 325 cases, 36 healthy controls and 16 water controls. Whole-blood validation: 411 cases, 63 healthy controls and 12 water controls. The healthy and water controls are used for background correction and are not analysed as patients. The plasma list also has the columns `total_ercc_reads` and `water_control`, and the whole-blood derivation list has `total_ercc_reads` and `taxon_report_available` (yes for the samples that have a CZID taxon report). Step 4 reads these two lists: the ERCC reads convert read counts to mass, and the flags identify the water controls and the samples with a taxon report. The code that made them from the full CZID sample overviews (not released) is shown, not run, in `microbial_analysis_derivation.Rmd`. The validation list is a reference list and is not read by the code.

**`protein_analysis.Rmd`** (step 2) fits linear models of plasma protein biomarkers against mortality (age, sex, malnutrition as covariates; Benjamini-Hochberg correction) and makes the protein box plots (Fig 1C). Inputs:

* `metadata.csv`: the single clinical file for every analysis; scripts add the clinical variables by subject ID. It holds the clinical data export columns used by the scripts (subject IDs, in-hospital mortality, age in months with decimals (`age_calc`, never rounded), sex, malnutrition, steroid use, case/control, plasma batch, qSOFA, the cohort assignment (`analysis_cohort`: derivation or validation, blank for the 63 validation healthy controls), the plasma DNA-seq and whole-blood RNA-seq file names (`plasma_dnaseq_filename`, `paxgene_rnaseq_filename`) and the blood culture organisms (`blood_culture_organisms`: organisms separated by "; ", blank = none reported; 36 patients)). It holds only the 835 patients whose data are in the gene counts files (736 sepsis cases and 99 healthy controls); patients who were not analysed are not included. Table 1 includes all 755 enrolled cases (331 derivation-period and 424 validation-period), so its counts are larger than the 325 and 411 analysed here.
* `plasma_biomarkers_derivation.csv`: the ten raw plasma protein concentrations (`il6`, `il8`, `ang2`, `tnfr1`, `proc`, `il10`, `il1ra`, `icam1`, `trem1`, `rage`; pg/mL) of the 323 derivation cases with plasma protein data. The script joins it to `metadata.csv` by `subject_id`, log-transforms the concentrations and z-scores them within the patients it analyzes.

**`cibersortx_neutrophil_mortality.Rmd`** (step 3) builds the bulk RNA-seq mixture file for the 325 patients and the single-cell reference input, both to upload to CIBERSORTx, then reads the CIBERSORTx results, tests cell-type proportions against mortality (Wilcoxon rank-sum, Benjamini-Hochberg across the 23 cell types) and makes Fig 1D and the all-cell-types supplementary table. Inputs:

* `processed_counts_derivation.csv`: gene counts used to build the mixture file (step 3), with the clinical variables from `metadata.csv`.
* `CIBERSORTx_Job_Results_Kwok_sc_ref_mortality.csv`: CIBERSORTx results (see "CIBERSORTx").
* `reference/kwok_2023/`: whole-blood single-cell reference (Kwok et al. 2023: counts `.mtx`, barcodes, features, cell metadata). Step 3 writes the reference sample file for CIBERSORTx (`Kwok-et-al_2023_ref_mat.txt`) into this folder.

**`microbial_analysis_derivation.Rmd`** (step 4) analyses the mNGS data in two parts. The first part is plasma DNA-seq: genus filtering, negative-binomial background correction, pathogen calls, bacterial pathogen mass, Shannon diversity, McNaughton dominance, Bray-Curtis PCoA and PERMANOVA, and Fisher tests for bacteria and viruses (Fig 2A-F), plus the DNA virome mass plot (Supp 3A). The second part applies the same workflow to whole-blood RNA-seq: virus calls, Fisher tests (Fig 2G), RNA virome mass (Supp 3B) and the table of pathogen calls per patient. Each part starts from a clean environment, so they do not share objects. The Anelloviridae reporting rule and the table that maps related virus taxa to one label are defined inside the script. Inputs:

* `plasma_DNAseq_mNGS_NBM.csv.gz`, `wholeblood_RNAseq_mNGS_NBM_derivation.csv.gz`: the background-corrected microbial tables, which the script starts from. Each row is the detection of a taxon (species level) in a sample, with abundance metrics (NT and NR counts, reads per million, z-scores) and taxon metadata (tax_id, name, category, ...). They were made from the CZID taxon reports as follows. Only species-level taxa with a positive tax_id and an NT alignment length of at least 50 bases were read. For plasma DNA, genera on a pre-filtering list were removed (except the species listed to be kept). Reads were then background-corrected with a negative binomial model fitted on the water controls (ERCC-normalised counts, `filter_background()` in `idseqr.R`), which gives a p-value (`p_val`) for each detection and its Benjamini-Hochberg adjusted value within the sample (`p_adj`). Only bacteria, eukaryotes and viruses are kept. The tables contain every detection after these steps; the thresholds below are applied inside each analysis.
  * Bacteria (pathogen calls): `p_adj < 0.05`, then the rules-based model (z-score against the other samples) and `nt_count > 10` with a z-score of at least 1, for taxa on the bacterial pathogen list.
  * Viruses (calls, cases only): `p_adj < 0.05`, `nt_rpm > 0.1`, `nr_rpm > 0`, for viruses on the CZID list or in Anelloviridae.
  * Virome mass: the same cutoffs and the same viruses as the virus calls.
  * Diversity, dominance and PCoA use all bacteria with `p_adj < 0.05`.
* The tables were made from the CZID taxon reports which are not included in this repository.
* `plasma_sample_derivation.csv` (see above): the plasma DNA-seq samples with their total ERCC reads and water-control flag. Subject IDs and the clinical variables (case/control, death, age, sex, malnutrition) are added from `metadata.csv`, whose `plasma_dnaseq_filename` column links each sample name (minus its trailing CZID job number) to its subject.
* Blood culture results are in `metadata.csv` (column `blood_culture_organisms`), used for the mNGS-or-culture bacterial pathogen definition.
* `PSFI_plasmaDNA_bacteria_RBM_include_list.xlsx`, `plasma_DNAseq_mNGS_prefiltering_list.csv`: taxon include / exclude lists for the rules-based model and pre-filtering. These lists were applied when the NBM tables were made from the CZID taxon reports, and the script reads them again.
* `CZID_virus_list.csv`: CZID viral pathogens used to call reportable viruses.
* For the whole-blood RNA-seq part: `whole_blood_sample_derivation.csv` (the batch 1 whole-blood RNA-seq samples with their total ERCC reads; its column `taxon_report_available` marks the samples that have a taxon report), plus `metadata.csv`.
* The second and third parts read the background-corrected tables above and the tables written by the parts before them (the pathogen tables and the RNA sample metadata), which the script writes to `output/results/` as it runs.

**`host_microbe_analysis.Rmd`** (step 5) tests gene expression and ssGSEA pathway scores against dominance and pathogen mass, with slope and adjusted p-values on each plot, and draws Fig 3A-H as one figure (`output/figures/host_microbe_fig3.svg` / `.png`) and as eight single-panel files (`output/figures/host_microbe_fig3A` to `host_microbe_fig3H`, svg and png). Only the 8 models shown in Fig 3 are fitted; adjusted p-values are Benjamini-Hochberg corrected within each group of plotted tests (the two OLAH tests of 3A-B and the four pathway-by-gene tests of 3E-H; 3C and 3D are single tests). The results are written to `output/results/hostmicrobe_lm_pvalues_*.csv`. It uses the plasma dominance and pathogen mass table from step 4 (run step 4 first) and the batch 1 counts and metadata files.

**`mortality_classifier.Rmd`** (step 6) fits nested 5-fold cross-validated LASSO classifiers (genes, proteins, microbial, combined, single biomarkers with and without dominance), compares AUCs with DeLong tests and draws Fig 4A-D (`output/figures/mortality_roc_derivation` as one figure and `mortality_roc_derivation_A` to `_D` as single panels), plus the validation-cohort ROC curves for the OLAH and sTREM1 classifiers (Fig 5A-B), each saved as its own file (`output/figures/mortality_roc_validation_A` and `_B`). It uses the plasma dominance table from step 4 (run step 4 first) and these inputs:

* the batch 1 and batch 2 counts and metadata files listed under `mortality_analysis.Rmd`.
* `metadata.csv` (qSOFA) and `plasma_biomarkers_derivation.csv` (the ten raw plasma protein concentrations; derivation patients without a biomarker record are left out).
* `plasma_sTREM1_validation.csv`: raw plasma sTREM1 (`trem1`) of the 409 validation cases that have a value, used only to test the sTREM1 classifier in the validation cohort (Fig 5B).

**`public_data.Rmd`** (step 7) runs GSEA (Reactome) on the published differential expression results of the independent US pediatric septic shock cohort (Banerjee et al. 2021, GEO GSE66099) and makes the pathway bar plot compared with our cohort (external cohort comparison cited in the text). Input: `GSE66099/Data Sheet 1.xlsx`, supplementary table of Banerjee et al. 2021 (Front Immunol), sheet "Table 4".

**`EARLI_data.Rmd`** (step 8) runs host differential expression (limma-voom, adjusted for age and sex) and Reactome GSEA for mortality in the EARLI adult sepsis cohort, and makes the matching pathway bar plot (Fig 5D). Inputs: `EARLI_host_counts/EARLI_2019.csv`, `EARLI_host_counts/EARLI_2025.csv` (counts) and `EARLI_host_counts/earli_rnaseqmetadata.csv` (metadata). These EARLI files are **not distributed** with this repository. If they are absent, the step prints a message and skips; if the script is run chunk by chunk, it stops with the error "EARLI input files not released with this repository"; the EARLI-derived results (Fig 5D, Supp. Data 10) are already in `output/results/` so step 9 still runs. To re-run the step, place the three files in `input/EARLI_host_counts/`.

Steps 7 and 8 do not use the derivation cohort.

**`assemble_figures.Rmd`** (step 9, run last) puts the panels saved by steps 1-8 (R objects in `output/results/plot_objects/`) together into the complete multi-panel figures with panel letters: Fig 1 (A-D), Fig 2 (A-G), Fig 3 (A-H), Fig 4 (A-D), Fig 5 (a OLAH ROC, b sTREM1 ROC, c validation GSEA, d EARLI GSEA), Supp Fig 2 (violin panel with its statistics table), Supp Fig 3 (A-B) and Supp Fig 4. Each complete figure is written to `output/figures/complete_figures/` as a 600 dpi PNG, an SVG and a vector PDF (Cairo PDF with embedded fonts), from `Fig1_complete` to `SuppFig4_complete`; these eight figures are the submitted figures. All main figures are 12 in wide with the same 15 pt panel letters. Odds-ratio panels draw a confidence interval that runs past the axis (infinite or above 100: E. hormaechei in Fig 2E, HIV-1 in Fig 2G) as an arrow from the lower bound; the values are in the source data. All PNG files in `output/figures/` are 600 dpi, with a white background; each GSEA plot has a version with the full Reactome pathway names (`*_full_pathway_names_*`) next to the polished one used in the paper. All figures use the same line width for axes, tick marks and plot frames (`AXIS_LINEWIDTH` in `cohort_setup.R`).

**Helper scripts.** `cohort_setup.R` defines the cohort lists and the output folders and is sourced by every script. `gsea_plot_helpers.R` holds the polished GSEA bar plot function used by steps 1, 7 and 8. `idseqr.R` reads CZID reports and does the background correction. `fix_svg_styles.R` is sourced by `cohort_setup.R`; its function `inline_svg_styles()` writes the line and fill defaults into each shape of the saved SVG figures, so axes and lines stay visible after the file is ungrouped in Illustrator or Inkscape.

`docs/figure_to_script_map.csv` lists which script and results table produce each figure panel.

### CIBERSORTx

CIBERSORTx runs on the CIBERSORTx web server (cibersortx.stanford.edu) with a custom signature matrix built from the Kwok et al. 2023 whole-blood single-cell reference (23 cell types). This is not the default LM22 matrix.

1. Step 3 (section 1 of the script, run by hand because it is large) writes the reference sample file `Kwok-et-al_2023_ref_mat.txt` into `reference/kwok_2023/`. It uses the whole Kwok atlas with apoptosing neutrophils excluded and at most 100 randomly sampled cells per cell population (`set.seed(123)`), as in the Kwok et al. Methods. Raw UMI counts are written out.
2. "Create Signature Matrix": upload `Kwok-et-al_2023_ref_mat.txt` (minimum expression 0.25, 100 replicates, sampling 0.5). Rename the downloaded signature matrix to a short file name.
3. "Impute Cell Fractions": upload the signature matrix and the mixture file written by section 2 of step 3 (`host_cibersortx_mixture_mortality.txt`), with S-mode batch correction (using `Kwok-et-al_2023_ref_mat.txt` as the reference sample file), relative mode, 1,000 permutations and quantile normalization off. S-mode correction depends on the uploaded mixture, so any change to the cohort changes the fractions.
4. Save the downloaded results as `input/CIBERSORTx_Job_Results_Kwok_sc_ref_mortality.csv` and rerun section 4 of step 3.

## Instructions

1. Install the packages listed under "Required hardware and software dependencies".
2. The input files are in `input/`. The CZID taxon report folders and the EARLI input files (see "Data availability") are not included; step 4 does not need the taxon reports, because it starts from the saved background-corrected tables, and step 8 (EARLI) stops with a message when its input files are missing.
3. Set the project folder (the folder that contains `code/` and `input/`) and run the scripts from `code/`, in the order of the step numbers above:

   ```r
   Sys.setenv(PSFI_PROJECT_DIR = "/path/to/this/repo")
   setwd("/path/to/this/repo/code")
   ```

Each step takes about 4 minutes or less on a laptop (about 15 minutes in total). Every plot is saved as both `.svg` and `.png`.

## Source data and outputs

Results tables (csv) are written to `output/results/`, and the data behind each figure panel to `output/results/source_data/`. Figures are written to `output/figures/` (`.svg` and `.png`). These folders are created when the scripts run; only the complete figure PDFs in `output/figures/complete_figures/` are stored in this repository. Final edits to the figures (font standardization and panel layout) were made in Inkscape.

The data underlying every figure panel are the csv files in `output/results/source_data/`. File names start with `derivation_` (Tanzanian derivation cohort) or `validation_` (Tanzanian validation cohort); the two external cohorts are named by study (`gsea_plot_earli_fig5D_*`, `gsea_plot_banerjee_suppfig4_*`), and the Fig 4 ROC files are `mortality_roc_derivation_panel*` / `mortality_roc_validation_panel*`. For the classifier ROC curves (Fig 4 and Fig 5A-B), which are plotted from curve summaries, the per-patient predicted probabilities are in `output/results/derivation_mortality_predicted_probabilities.csv` (derivation, 308 patients) and `output/results/validation_mortality_predicted_probabilities.csv` (validation, 411 patients); the AUCs can be recomputed from these. `docs/figure_to_script_map.csv` lists the script, results tables, figure files and source data behind each panel.

## Additional outputs, not in the manuscript

These outputs are produced by the scripts and kept as secondary results. None of them is reported in the manuscript.

* **Whole-blood RNA-seq virome summary tables.** `output/results/source_data/wholeblood_rnaseq_virome_derivation_panel1.csv` (percent of patients with each virus detected, by outcome), `..._panel2.csv` (Fisher exact test, odds ratio, confidence interval, P and BH-adjusted P per virus; `ci_beyond_axis` marks viruses drawn in Fig 2G as an arrow because the upper confidence limit lies beyond the axis, i.e. HIV-1) and `..._panel3.csv` (virome mass per sample). They hold the same data as Fig 2G and Supp Fig 3B in summary form.
* **Full-pathway-name GSEA bar plots.** The versions of the Fig 1B, Fig 5C, Fig 5D and Supp Fig 4 bar plots with complete Reactome pathway names (`output/figures/*_full_pathway_names_*`, with matching `output/results/source_data/*_full_pathway_names_*` files). The manuscript figures use the simplified plots with selected pathways.
* **Validation-cohort volcano plot.** `output/figures/validation_volcano_plot_mortality.png` and `output/results/source_data/validation_volcano_plot_mortality_panel1.csv`. Only the adjusted P value for OLAH in the validation cohort is quoted in the text.

## Data availability

The input files used by the scripts are in `input/` (subject IDs are anonymized). Not included: the CZID taxon report folders `psfi_decontam_25952/` (plasma DNA-seq) and `seq173_tanzania_psfi_rnaseq_novaseq_17773/` (whole-blood RNA-seq), which are not needed to run the scripts (step 4 starts from the saved tables), and the large CIBERSORTx single-cell reference files in `reference/kwok_2023/` (see "CIBERSORTx"). The full CZID sample overviews are not released. `input/` holds three small sample tables made from them (`plasma_sample_derivation.csv`, `whole_blood_sample_derivation.csv` and `whole_blood_sample_validation.csv`): `sample_name`, `subject_id` and `sample_type`, plus `total_ercc_reads` and the water-control flag (plasma) or the taxon-report flag (whole-blood derivation). A table of every input file (contents, size, which script reads it) is in `docs/data_dictionary.md`. The EARLI input files (step 8) and the raw CZID taxon reports are not included in this repository.

## Required hardware and software dependencies

R version 4.5.1 (2025-06-13), aarch64-apple-darwin20, macOS Sequoia 15.8.1. The results were produced with these versions.

CRAN packages

| Package | Version |
|---|---|
| tidyverse | 2.0.0 |
| dplyr | 1.2.1 |
| tidyr | 1.3.2 |
| ggplot2 | 4.0.3 |
| stringr | 1.6.0 |
| tibble | 3.3.1 |
| readr | 2.2.0 |
| purrr | 1.2.2 |
| readxl | 1.6.0 |
| openxlsx | 4.2.9 |
| data.table | 1.18.6.1 |
| glmnet | 5.2 |
| tidymodels | 1.5.0 |
| rsample | 1.3.2 |
| pROC | 1.19.1 |
| vegan | 2.7-6 |
| ggbeeswarm | 0.7.3 |
| ggrepel | 0.9.8 |
| patchwork | 1.3.2 |
| cowplot | 1.2.0 |
| scales | 1.4.0 |
| msigdbr | 26.1.1 |
| Seurat | 5.6.0 |
| Matrix | 1.7-6 |
| MASS | 7.3-66 |
| ragg | 1.5.2 |
| systemfonts | 1.3.2 |
| knitr | 1.52 |
| rmarkdown | 2.32 |

Bioconductor packages

| Package | Version |
|---|---|
| limma | 3.66.0 |
| edgeR | 4.8.2 |
| DESeq2 | 1.48.2 |
| fgsea | 1.34.2 |
| GSVA | 2.4.9 |
| AnnotationDbi | 1.72.0 |
| org.Hs.eg.db | 3.21.0 |

`org.Hs.eg.db` and `AnnotationDbi` map Ensembl IDs to gene symbols for labels in `mortality_analysis.Rmd`. `R.utils` (2.13.0) is used only by the reference chunks in `microbial_analysis_derivation.Rmd` that are shown but not run.

Full `sessionInfo()` output is in `docs/sessionInfo.txt`.

## License

MIT License (see `LICENSE`).
