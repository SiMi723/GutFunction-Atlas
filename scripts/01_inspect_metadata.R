# Stage A: Metadata inspection across Bioconductor curatedMetagenomicData
# Produces:
#   - results/reports/metadata_schema_summary.csv
#   - results/reports/stool_study_audit.csv
#   - results/reports/available_modalities_by_study.csv

# Ensure personal R 4.6 user library is on .libPaths()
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
  library(dplyr)
  library(tidyr)
  library(readr)
  library(jsonlite)
})

dir.create("results/reports", recursive = TRUE, showWarnings = FALSE)

cat("=== GutFunction Atlas: Stage A Metadata Inspection ===\n")
cat("R version:", R.version.string, "\n")
cat("curatedMetagenomicData version:", as.character(packageVersion("curatedMetagenomicData")), "\n")

meta <- curatedMetagenomicData::sampleMetadata
cat("Total samples in sampleMetadata:", nrow(meta), "\n")
cat("Total columns in sampleMetadata:", ncol(meta), "\n")

# 1. Inspect metadata schema & missingness across all columns
schema_summary <- tibble(
  column = colnames(meta),
  dtype = vapply(meta, function(x) paste(class(x), collapse = ","), character(1)),
  n_non_missing = vapply(meta, function(x) sum(!is.na(x)), integer(1)),
  pct_missing = round(vapply(meta, function(x) mean(is.na(x)) * 100, numeric(1)), 2),
  n_unique = vapply(meta, function(x) length(unique(na.omit(x))), integer(1))
)
write_csv(schema_summary, "results/reports/metadata_schema_summary.csv")

# 2. Filter stool / fecal samples (inspect body_site values first)
body_site_counts <- meta |>
  count(body_site, sort = TRUE)
write_csv(body_site_counts, "results/reports/body_site_counts.csv")
print(body_site_counts)

stool_meta <- meta |>
  filter(body_site == "stool")
cat("Total stool samples:", nrow(stool_meta), "\n")
cat("Total stool studies:", length(unique(stool_meta$study_name)), "\n")

# 3. Check modality availability via curatedMetagenomicData(pattern, dryrun = TRUE)
available_resources <- curatedMetagenomicData::curatedMetagenomicData(".+", dryrun = TRUE)
res_df <- tibble(resource = available_resources) |>
  mutate(
    # Resource names follow YYYY-MM-DD.StudyName.dataType
    study_name = sub("^[0-9-]+\\.([^.]+)\\..+$", "\\1", resource),
    data_type = sub("^[0-9-]+\\.[^.]+\\.(.+)$", "\\1", resource)
  )

modality_summary <- res_df |>
  distinct(study_name, data_type) |>
  mutate(present = TRUE) |>
  pivot_wider(names_from = data_type, values_from = present, values_fill = FALSE)

write_csv(modality_summary, "results/reports/available_modalities_by_study.csv")

# 4. Audit every stool study
study_audit <- stool_meta |>
  group_by(study_name) |>
  summarise(
    n_samples = n(),
    n_unique_subjects = n_distinct(subject_id, na.rm = TRUE),
    n_missing_subject_id = sum(is.na(subject_id)),
    has_repeated_measures = n_samples > n_unique_subjects,
    mean_samples_per_subject = round(n_samples / pmax(n_unique_subjects, 1), 2),
    n_study_conditions = n_distinct(study_condition, na.rm = TRUE),
    study_condition_dist = paste(
      names(sort(table(study_condition, useNA = "ifany"), decreasing = TRUE)),
      as.integer(sort(table(study_condition, useNA = "ifany"), decreasing = TRUE)),
      sep = ":",
      collapse = "; "
    ),
    disease_dist = paste(
      head(names(sort(table(disease, useNA = "ifany"), decreasing = TRUE)), 6),
      head(as.integer(sort(table(disease, useNA = "ifany"), decreasing = TRUE)), 6),
      sep = ":",
      collapse = "; "
    ),
    pct_age_present = round(mean(!is.na(age)) * 100, 1),
    pct_gender_present = round(mean(!is.na(gender)) * 100, 1),
    pct_bmi_present = round(mean(!is.na(BMI)) * 100, 1),
    pct_antibiotics_present = round(mean(!is.na(antibiotics_current_use)) * 100, 1),
    countries = paste(unique(na.omit(country)), collapse = ","),
    age_categories = paste(unique(na.omit(age_category)), collapse = ","),
    .groups = "drop"
  ) |>
  left_join(modality_summary, by = "study_name") |>
  arrange(desc(n_unique_subjects))

write_csv(study_audit, "results/reports/stool_study_audit.csv")

cat("\nTop 20 stool studies by unique subject count:\n")
print(
  study_audit |>
    select(study_name, n_samples, n_unique_subjects, has_repeated_measures, study_condition_dist) |>
    head(20),
  n = 20, width = 160
)

cat("\nStage A metadata audit complete.\n")
