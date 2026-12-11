# Stage B: Aligned multi-modal data extraction from Bioconductor curatedMetagenomicData
# Uses sampleMetadata + returnSamples() per current Bioconductor documentation.
# Exports:
#   - data/raw/sample_metadata.csv
#   - data/raw/relative_abundance.csv
#   - data/raw/pathway_abundance.csv
#   - results/reports/extraction_validation.json

local({
  candidates <- unique(c(
    Sys.getenv("R_LIBS_USER", unset = ""),
    file.path(Sys.getenv("LOCALAPPDATA", unset = ""), "R", "win-library", "4.6"),
    "C:/Users/simi/AppData/Local/R/win-library/4.6"
  ))
  for (p in candidates) {
    if (nzchar(p) && dir.exists(p)) {
      .libPaths(unique(c(normalizePath(p, winslash = "/"), .libPaths())))
    }
  }
  options(timeout = 600, repos = c(CRAN = "https://cloud.r-project.org"))
})

suppressPackageStartupMessages({
  library(curatedMetagenomicData)
  library(SummarizedExperiment)
  library(dplyr)
  library(readr)
  library(yaml)
  library(jsonlite)
})

cfg <- yaml::read_yaml("config/config.yaml")
study <- cfg$cohort$study_name
body_site_req <- cfg$cohort$body_site
pos_lbl <- cfg$cohort$positive_label
neg_lbl <- cfg$cohort$negative_label
ctrl_disease_req <- cfg$cohort$required_control_disease

dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("results/reports", recursive = TRUE, showWarnings = FALSE)

cat("=== GutFunction Atlas: Stage B Data Extraction ===\n")
cat("Target study:", study, "| Comparison:", pos_lbl, "vs", neg_lbl, "\n")

# Filter sampleMetadata for eligible stool samples in the selected cohort
meta_all <- curatedMetagenomicData::sampleMetadata |>
  filter(study_name == study, body_site == body_site_req)

meta_filtered <- meta_all |>
  filter(
    study_condition == pos_lbl |
      (study_condition == neg_lbl & disease == ctrl_disease_req)
  ) |>
  select(where(~ !all(is.na(.x))))

cat("Total samples in study:", nrow(meta_all), "\n")
cat("Eligible binary comparison samples:", nrow(meta_filtered), "\n")
cat("Unique subjects in eligible subset:", n_distinct(meta_filtered$subject_id), "\n")

# Extract relative_abundance (species short names) and pathway_abundance via returnSamples()
cat("Fetching relative_abundance via returnSamples()...\n")
tse_tax <- curatedMetagenomicData::returnSamples(
  meta_filtered,
  dataType = "relative_abundance",
  counts = FALSE,
  rownames = "short"
)

cat("Fetching pathway_abundance via returnSamples()...\n")
se_pw <- curatedMetagenomicData::returnSamples(
  meta_filtered,
  dataType = "pathway_abundance",
  counts = FALSE
)

# Align sample IDs strictly across metadata, taxonomy, and pathway modalities
ids_meta <- meta_filtered$sample_id
ids_tax <- colnames(tse_tax)
ids_pw <- colnames(se_pw)

common_ids <- Reduce(intersect, list(ids_meta, ids_tax, ids_pw))
stopifnot(length(common_ids) > 0)
stopifnot(!anyDuplicated(common_ids))

if (length(common_ids) != length(ids_meta) ||
    length(common_ids) != length(ids_tax) ||
    length(common_ids) != length(ids_pw)) {
  stop("Sample mismatch detected across modalities during Stage B extraction!")
}

# Enforce identical deterministic ordering
common_ids <- sort(common_ids)
meta_aligned <- meta_filtered |>
  filter(sample_id %in% common_ids) |>
  arrange(match(sample_id, common_ids))

tax_mat <- t(as.matrix(SummarizedExperiment::assay(tse_tax, "relative_abundance")[, common_ids, drop = FALSE]))
pw_mat <- t(as.matrix(SummarizedExperiment::assay(se_pw, "pathway_abundance")[, common_ids, drop = FALSE]))

stopifnot(identical(meta_aligned$sample_id, rownames(tax_mat)))
stopifnot(identical(meta_aligned$sample_id, rownames(pw_mat)))
stopifnot(!anyNA(tax_mat), !anyNA(pw_mat))

cat("Aligned dimensions:\n")
cat("  Metadata:", nrow(meta_aligned), "x", ncol(meta_aligned), "\n")
cat("  Taxonomy (samples x species):", nrow(tax_mat), "x", ncol(tax_mat), "\n")
cat("  Pathways (samples x pathways):", nrow(pw_mat), "x", ncol(pw_mat), "\n")
cat("  Taxonomy sample sum range:", paste(round(range(rowSums(tax_mat)), 4), collapse = " .. "), "\n")
cat("  Pathway sample sum range:", paste(round(range(rowSums(pw_mat)), 4), collapse = " .. "), "\n")

# Export tables with explicit sample_id column as first column
write_csv(meta_aligned, "data/raw/sample_metadata.csv")

tax_df <- tibble::rownames_to_column(as.data.frame(tax_mat, check.names = FALSE), var = "sample_id")
write_csv(tax_df, "data/raw/relative_abundance.csv")

pw_df <- tibble::rownames_to_column(as.data.frame(pw_mat, check.names = FALSE), var = "sample_id")
write_csv(pw_df, "data/raw/pathway_abundance.csv")

validation_report <- list(
  study_name = study,
  curatedMetagenomicData_version = as.character(packageVersion("curatedMetagenomicData")),
  n_study_total_samples = nrow(meta_all),
  n_eligible_samples = nrow(meta_aligned),
  n_unique_subjects = n_distinct(meta_aligned$subject_id),
  condition_counts = as.list(table(meta_aligned$study_condition)),
  n_taxonomy_features = ncol(tax_mat),
  n_pathway_features = ncol(pw_mat),
  taxonomy_sample_sum_range = as.numeric(range(rowSums(tax_mat))),
  pathway_sample_sum_range = as.numeric(range(rowSums(pw_mat))),
  ids_identical_across_modalities = identical(meta_aligned$sample_id, rownames(tax_mat)) &&
    identical(meta_aligned$sample_id, rownames(pw_mat)),
  no_duplicate_samples = !anyDuplicated(common_ids),
  no_na_in_abundances = !anyNA(tax_mat) && !anyNA(pw_mat)
)

write_json(validation_report, "results/reports/extraction_validation.json", pretty = TRUE, auto_unbox = TRUE)
cat("Stage B extraction and alignment validation succeeded.\n")
