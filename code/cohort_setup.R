# cohort_setup.R -- shared setup for the mortality-paper code.
# Every script in this folder sources this file. It sets the output/results/ and output/figures/ folders and defines the
# subject list used to restrict the sepsis cases. Controls (healthy / water) are excluded from the analyses;
# they are used only as references in the plasma mNGS (water controls for background correction, healthy controls for the Z-score).
cohort_dir <- Sys.getenv("PSFI_PROJECT_DIR", unset = normalizePath(".."))
results_dir <- file.path(cohort_dir, "output", "results")   # tables / csv / tsv / source data
figures_dir <- file.path(cohort_dir, "output", "figures")   # figures (svg / png / pdf)
# All input files are in input/. File names say which cohort a file belongs to (..._derivation, ..._validation);
# metadata.csv holds the clinical data of both cohorts and the cohort assignment.
data_dir       <- file.path(cohort_dir, "input")   # the input files (data_dir = the input/ folder)
derivation_dir <- data_dir   # derivation files are in input/ (names end in _derivation)
validation_dir <- data_dir   # validation files are in input/ (names end in _validation)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

# One file holds all clinical data and defines the cohorts: input/metadata.csv, one row per patient. The columns
# analysis_cohort (derivation or validation; blank = healthy control, not analysed as a patient), plasma_dnaseq_filename and paxgene_rnaseq_filename
# define the cohorts and link the sequencing files to the patients.
clinical_all <- read.csv(file.path(data_dir, "metadata.csv"), colClasses = "character", stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(clinical_all$subject_id))
cohort_table <- clinical_all[clinical_all$analysis_cohort %in% c("derivation", "validation"), ]
cohort_table$cohort <- cohort_table$analysis_cohort
rownames(cohort_table) <- NULL

# Derivation cohort: the sepsis cases (case_control = 1) with host RNA-seq. Controls (healthy / water) are excluded from the analyses.
derivation_ids <- cohort_table$subject_id[cohort_table$cohort == "derivation"]   # cases and controls
cohort_subjects <- cohort_table$subject_id[cohort_table$cohort == "derivation" & cohort_table$case_control %in% "1"]
stopifnot(length(cohort_subjects) == 325)

# Validation cohort (411 cases). The derivation and validation subjects must never overlap.
# Scripts that read validation files call assert_not_derivation() on the subject IDs they load.
validation_subjects <- cohort_table$subject_id[cohort_table$cohort == "validation"]
stopifnot(length(validation_subjects) == 411, !any(validation_subjects %in% derivation_ids))
assert_not_derivation <- function(ids) {
  overlap <- intersect(as.character(ids), cohort_subjects)
  if (length(overlap) > 0)
    stop("Validation data contain ", length(overlap), " derivation subjects: ",
         paste(head(overlap, 5), collapse = ", "))
  invisible(TRUE)
}

# ---- Clinical data: input/metadata.csv is the only clinical file ------------------------------------------------------
# It holds sex, age, malnutrition, steroids, in-hospital mortality and qSOFA. Age is
# age_calc (months, with decimals) and is never rounded. No other data file carries clinical variables; scripts add them
# from here by subject_id with get_clinical().
get_clinical <- function(ids) {
  ids <- as.character(ids)
  has <- !(is.na(ids) | ids == "")
  x <- clinical_all[match(ids, clinical_all$subject_id), , drop = FALSE]
  stopifnot(all(!has | !is.na(x$subject_id)))   # every subject must be in metadata.csv
  out <- data.frame(
    record_id = as.integer(x$record_id), subject_id = ifelse(has, ids, ""), sex = x$sex,
    malnut_mod_sev = x$malnut_mod_sev, case_control = as.integer(x$case_control), steroids = as.integer(x$steroids),
    age = as.numeric(x$age_calc),
    death = ifelse(has, as.integer(x$mort_inhosp == "Died"), NA_integer_),   # 1 = died, 0 = survived (and controls)
    stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}
# Sample (subject) IDs of a processed counts file, in column order
counts_sample_ids <- function(path) {
  nm <- names(read.csv(path, nrows = 1, check.names = FALSE))[-1]
  nm[nm != "gene_name"]
}
# Plasma DNA-seq samples -> subject: the sample name is the plasma_dnaseq_filename of metadata.csv without its trailing
# CZID job number. Water controls are not in metadata.csv and get no subject.
plasma_sample_subject <- local({
  fn <- sub("_[0-9]+$", "", cohort_table$plasma_dnaseq_filename)
  ok <- !is.na(cohort_table$plasma_dnaseq_filename) & nzchar(cohort_table$plasma_dnaseq_filename)
  setNames(cohort_table$subject_id[ok], fn[ok])
})
stopifnot(!anyDuplicated(names(plasma_sample_subject)))
# Plasma sample table (CZID metrics only) + subject_id and clinical variables from metadata.csv
read_plasma_metadata <- function(path) {
  m <- read.csv(path, stringsAsFactors = FALSE)
  m <- m[, !(names(m) %in% c("subject_id", "case_control", "death", "age", "sex", "malnut_mod_sev")), drop = FALSE]   # clinical variables only come from metadata.csv
  cl <- get_clinical(unname(plasma_sample_subject[m$sample_name]))
  cbind(m, cl[, c("subject_id", "case_control", "death", "age", "sex", "malnut_mod_sev")])
}

# ---- One text size for every figure ----------------------------------------------------------------------------
# FIG_TEXT_PT (points) is the size of all text in the main and supplementary figures (axis labels, tick labels, titles,
# legends, P values, table text). Change it here to resize the text of every figure at once.
FIG_TEXT_PT <- 12
# FIG_TAG_PT: size of the bold lowercase panel letters (a, b, c ...). 15 pt on the 12 in canvas is about 8 pt when the figure is
# placed 6.5 in wide, the size Nature journals ask for.
FIG_TAG_PT <- 15

# ---- One line width for the axes of every figure -------------------------------------------
# AXIS_LINEWIDTH (ggplot2 linewidth, mm) is used for axis lines, axis tick marks and the frame around a plot box in all
# main and supplementary figures (1 = 2.13 pt in the svg). theme_classic() and theme_bw() are masked so that every plot
# gets it; the few places that set axis lines by hand use AXIS_LINEWIDTH too.
AXIS_LINEWIDTH <- 0.5
# BORDER_LINEWIDTH: line width of the frame around a plot box (ROC, GSEA, ...). The frame is clipped to the plot box, so only half of
# it shows: 1.0 draws 2.13 pt, of which 1.07 pt shows, the same as the axes (Fig 4 draws its frames unclipped at BORDER_LINEWIDTH / 2).
BORDER_LINEWIDTH <- 1.0
# BOX_LINEWIDTH: box plot and violin outlines (and medians) in Figs 1-3 = 2.13 pt in the svg
BOX_LINEWIDTH <- 1.0
theme_classic <- function(...) {
  ggplot2::theme_classic(...) +
    ggplot2::theme(axis.line  = ggplot2::element_line(linewidth = AXIS_LINEWIDTH, colour = "black"),
                   axis.ticks = ggplot2::element_line(linewidth = AXIS_LINEWIDTH, colour = "black"))
}
theme_bw <- function(...) {
  ggplot2::theme_bw(...) +
    ggplot2::theme(panel.border = ggplot2::element_rect(linewidth = BORDER_LINEWIDTH, colour = "black"),
                   axis.ticks   = ggplot2::element_line(linewidth = AXIS_LINEWIDTH, colour = "black"))
}

# ---- Save every plot as BOTH png and svg ----------------------------------
# Masks ggplot2::ggsave: whenever a script saves a .png or .svg, the other format is
# written next to it with the same name and size (png default 600 dpi).
# The plot is evaluated once and reused, so both files are identical.
source("fix_svg_styles.R")  # inline_svg_styles(): keeps axes/lines visible after ungrouping an SVG
ggsave_original <- ggplot2::ggsave
ggsave <- function(filename, plot = ggplot2::last_plot(), ...) {
  force(plot)
  out <- ggsave_original(filename, plot = plot, ...)
  ext <- tolower(tools::file_ext(filename))
  if (ext == "svg") inline_svg_styles(filename)
  if (ext %in% c("png", "svg")) {
    other_ext <- if (ext == "png") "svg" else "png"
    other <- sub(paste0("\\.", ext, "$"), paste0(".", other_ext), filename, ignore.case = TRUE)
    args <- list(...)
    args$device <- NULL   # let ggsave pick the device from the new extension
    if (other_ext == "png" && is.null(args$dpi)) args$dpi <- 600
    if (other_ext == "svg") args$dpi <- NULL
    do.call(ggsave_original, c(list(filename = other, plot = plot), args))
    if (other_ext == "svg") inline_svg_styles(other)
  }
  invisible(out)
}

# ---- Healthy controls in the count files ----------------------------------------
# The gene-count and metadata files hold the sepsis cases plus healthy controls.
# Only the cases are analysed here; this prints the split wherever those files are read.
note_controls_not_used <- function(metadata, label) {
  is_case <- !is.na(metadata$case_control) & metadata$case_control == "1"
  cat(sprintf(paste0("NOTE: %s lists %d samples = %d sepsis cases + %d healthy controls. ",
                     "The healthy controls are not used in any analysis here; all analyses use the %d cases only.\n"),
              label, nrow(metadata), sum(is_case), sum(!is_case), sum(is_case)))
}

# ---- Reproducibility: global random seed -------------------------------------
# Every script/Rmd sources this file first, so all of them start from the same RNG state.
# Covers beeswarm/quasirandom point placement, ggrepel label placement and any other
# unseeded random step. Analyses that already call set.seed() themselves (fgsea, PERMANOVA,
# LASSO CV, CIBERSORTx cell sampling) are unchanged, so their numbers stay identical.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")  # fixed generator so the seed gives the same draws on any R >= 3.6
set.seed(123)

# ---- Save plot objects for the complete-figure script (assemble_figures.Rmd) ---------
save_plot_object <- function(p, name) {
  d <- file.path(results_dir, "plot_objects")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  saveRDS(p, file.path(d, paste0(name, ".rds")))
  invisible(p)
}
