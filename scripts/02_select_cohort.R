# Stage A2: Detailed subject-level comparison of candidate cohorts and formal cohort selection
# Produces:
#   - results/reports/cohort_comparison_report.csv
#   - results/reports/selected_cohort_metadata_summary.json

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
  library(readr)
  library(jsonlite)
})

dir.create("results/reports", recursive = TRUE, showWarnings = FALSE)

meta <- curatedMetagenomicData::sampleMetadata |>
  filter(body_site == "stool")

candidate_studies <- c(
  "YachidaS_2019",
  "NielsenHB_2014",
  "HMP_2019_ibdmdb",
  "VilaAV_2018",
  "JieZ_2017",
  "QinJ_2012",
  "QinN_2014",
  "MetaCardis_2020_a",
  "WirbelJ_2018",
  "ZellerG_2014",
  "ZhuF_2020",
  "RubelMA_2020",
  "IjazUZ_2017"
)

available_resources <- curatedMetagenomicData::curatedMetagenomicData(".+", dryrun = TRUE)

audit_rows <- list()
for (st in candidate_studies) {
  sub <- meta |> filter(study_name == st)
  # Check baseline/first sample per subject for subject-level phenotype counts
  sub_first <- sub |>
    arrange(subject_id, days_from_first_collection, visit_number, sample_id) |>
    distinct(subject_id, .keep_all = TRUE)

  cond_subj_tbl <- table(sub_first$study_condition, useNA = "ifany")
  dis_subj_tbl <- table(sub_first$disease, useNA = "ifany")

  has_rel <- any(grepl(paste0("\\.", st, "\\.relative_abundance$"), available_resources))
  has_pw <- any(grepl(paste0("\\.", st, "\\.pathway_abundance$"), available_resources))

  audit_rows[[st]] <- tibble(
    study_name = st,
    body_site = "stool",
    n_samples = nrow(sub),
    n_unique_subjects = n_distinct(sub$subject_id),
    repeated_measures = nrow(sub) > n_distinct(sub$subject_id),
    subject_condition_dist = paste(names(cond_subj_tbl), as.integer(cond_subj_tbl), sep = ":", collapse = "; "),
    subject_disease_dist = paste(head(names(sort(dis_subj_tbl, decreasing = TRUE)), 5),
                                 head(as.integer(sort(dis_subj_tbl, decreasing = TRUE)), 5),
                                 sep = ":", collapse = "; "),
    pct_age_nonmissing = round(mean(!is.na(sub_first$age)) * 100, 1),
    pct_gender_nonmissing = round(mean(!is.na(sub_first$gender)) * 100, 1),
    pct_bmi_nonmissing = round(mean(!is.na(sub_first$BMI)) * 100, 1),
    pct_antibiotics_nonmissing = round(mean(!is.na(sub_first$antibiotics_current_use)) * 100, 1),
    countries = paste(unique(na.omit(sub_first$country)), collapse = ","),
    age_categories = paste(unique(na.omit(sub_first$age_category)), collapse = ","),
    has_relative_abundance = has_rel,
    has_pathway_abundance = has_pw
  )
}

comp_df <- bind_rows(audit_rows)

# Inspect NielsenHB_2014 and YachidaS_2019 in detail (covariates by phenotype!)
cat("=== Detailed Check: NielsenHB_2014 (IBD vs Control) ===\n")
nielsen <- meta |>
  filter(study_name == "NielsenHB_2014") |>
  arrange(subject_id, days_from_first_collection, visit_number, sample_id) |>
  distinct(subject_id, .keep_all = TRUE)
print(nielsen |> group_by(study_condition, disease, country) |> summarise(
  n = n(),
  age_mean = round(mean(age, na.rm = TRUE), 1),
  bmi_mean = round(mean(BMI, na.rm = TRUE), 1),
  pct_abx_info = round(mean(!is.na(antibiotics_current_use)) * 100, 1),
  .groups = "drop"
))

cat("\n=== Detailed Check: YachidaS_2019 (CRC vs Control) ===\n")
yachida <- meta |>
  filter(study_name == "YachidaS_2019")
print(yachida |> group_by(study_condition, disease, country) |> summarise(
  n = n(),
  age_mean = round(mean(age, na.rm = TRUE), 1),
  bmi_mean = round(mean(BMI, na.rm = TRUE), 1),
  pct_male = round(mean(gender == "male", na.rm = TRUE) * 100, 1),
  pct_abx_info = round(mean(!is.na(antibiotics_current_use)) * 100, 1),
  .groups = "drop"
))

cat("\n=== Detailed Check: HMP_2019_ibdmdb (IBD vs Control) ===\n")
ibdmdb <- meta |>
  filter(study_name == "HMP_2019_ibdmdb") |>
  arrange(subject_id, days_from_first_collection, visit_number, sample_id) |>
  distinct(subject_id, .keep_all = TRUE)
print(ibdmdb |> group_by(study_condition, disease) |> summarise(
  n = n(),
  age_mean = round(mean(age, na.rm = TRUE), 1),
  pct_bmi = round(mean(!is.na(BMI)) * 100, 1),
  pct_abx_no = round(mean(antibiotics_current_use == "no", na.rm = TRUE) * 100, 1),
  .groups = "drop"
))

cat("\n=== Detailed Check: JieZ_2017 (ACVD vs Control) ===\n")
jiez <- meta |> filter(study_name == "JieZ_2017")
print(jiez |> group_by(study_condition, disease) |> summarise(
  n = n(),
  age_mean = round(mean(age, na.rm = TRUE), 1),
  pct_bmi = round(mean(!is.na(BMI)) * 100, 1),
  pct_abx_no = round(mean(antibiotics_current_use == "no", na.rm = TRUE) * 100, 1),
  .groups = "drop"
))

cat("\n=== Detailed Check: QinN_2014 (Cirrhosis vs Control) ===\n")
qinn <- meta |> filter(study_name == "QinN_2014")
print(qinn |> group_by(study_condition) |> summarise(
  n = n(),
  age_mean = round(mean(age, na.rm = TRUE), 1),
  bmi_mean = round(mean(BMI, na.rm = TRUE), 1),
  pct_abx_no = round(mean(antibiotics_current_use == "no", na.rm = TRUE) * 100, 1),
  .groups = "drop"
))

write_csv(comp_df, "results/reports/cohort_comparison_report.csv")
cat("\nCohort comparison report written to results/reports/cohort_comparison_report.csv\n")
