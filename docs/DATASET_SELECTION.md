# Dataset Selection Report

## 1. Selection Criteria

To investigate whether microbial functional pathway profiles complement or improve upon taxonomic abundance profiles when distinguishing gut-health phenotypes, candidate cohorts in Bioconductor `curatedMetagenomicData` (`v3.22.0`, 22,588 total samples across 93 studies, including 21,030 stool samples across 86 studies) were audited against six criteria:

1. **Body site:** Human `stool` samples only.
2. **Clear binary case-control contrast:** Verified disease vs. healthy labels without multi-morbidity ambiguity or single-class absence.
3. **Independent subject power:** Adequate unique subjects in both groups without severe class imbalance.
4. **Confounder control:** Single-country or balanced demographic structure (avoiding geographic/age separation between cases and controls).
5. **Dual-modality availability:** Both MetaPhlAn3 `relative_abundance` and HUMAnN3 `pathway_abundance` present.
6. **Metadata completeness:** Availability of core covariates (age, sex, BMI).

## 2. Candidate Cohort Comparison

Generated directly from `scripts/01_inspect_metadata.R` and `scripts/02_select_cohort.R` ([cohort_comparison_report.csv](file:///C:/Users/simi/GutFunction-Atlas/results/reports/cohort_comparison_report.csv)):

| Study | Samples | Unique Subjects | Repeated Measures | Subject-Level Phenotype Distribution | Age / Sex / BMI / Abx (%) | Countries | Modalities | Decision & Rationale |
| --- | ---: | ---: | --- | --- | --- | --- | --- | --- |
| **`YachidaS_2019`** | **616** | **616** | **No** | `CRC:258`, `control:251` (`healthy:246`, `few_polyps:5`), `adenoma:67`, `carcinoma_surgery_history:40` | **100 / 100 / 99.8 / 0** | **JPN** | **Tax + PW** | **SELECTED (Primary Cohort).** Largest single-country, non-repeated-measure, balanced case-control subset (`258 CRC` vs `246 healthy`; 504 independent subjects) with 100% age/sex, 99.8% BMI, and matched age/BMI across groups. |
| `NielsenHB_2014` | 396 | 318 | Yes (1.25x) | `control:236`, `IBD:82` | 100 / 100 / 100 / 55.7 | DNK, ESP | Tax + PW | **Rejected.** Severe country/age/BMI confounding: all 82 IBD subjects are from Spain (`ESP`, mean age 40.6, BMI 23.8), whereas 177/236 controls are from Denmark (`DNK`, mean age 55.9, BMI 29.3). |
| `HMP_2019_ibdmdb` | 1627 | 130 | Yes (12.52x) | `IBD:103`, `control:27` | 95.4 / 100 / 63.1 / 100 | USA | Tax + PW | **Rejected.** Despite 1,627 samples, only 130 independent subjects with severe imbalance (`27` healthy controls vs `103` IBD) and differential baseline antibiotic exposure (`17.5%` IBD vs `3.7%` control). |
| `VilaAV_2018` | 355 | 355 | No | `IBD:355` | 0 / 100 / 0 / 0 | NLD | Tax + PW | **Rejected.** Single-class cohort (0 healthy controls) and missing age/BMI. |
| `IjazUZ_2017` | 94 | 50 | Yes (1.88x) | `control:38`, `IBD:12` | 98 / 22 / 0 / 100 | GBR | Tax + PW | **Rejected.** Underpowered (`12` IBD subjects) and missing sex/BMI. |
| `MetaCardis_2020_a` | 1831 | 1831 | No | `control:642`, `T2D:550`, `IGT:275`, `CAD:269`, `HF:95` | 71.9 / 71.9 / 71.5 / 94.3 | FRA, DEU, DNK | Tax + PW | **Rejected as primary.** Multi-country heterogeneity, 28% missing age/sex/BMI, and overlapping metabolic syndrome (`MS:365`) inside the nominal `control` group (`healthy:234` vs `control:642`). |
| `JieZ_2017` | 385 | 385 | No | `ACVD:214`, `control:171` | 98.2 / 98.7 / 81.3 / 100 | CHN | Tax + PW | Strong secondary candidate (`385` subjects, single country CHN), slightly smaller and 18.7% missing BMI. |
| `QinJ_2012` | 363 | 363 | No | `control:174`, `T2D:170`, `NA:19` | 94.8 / 94.8 / 94.8 / 100 | CHN | Tax + PW | Strong secondary candidate, smaller than `YachidaS_2019` and has 19 unlabeled `study_condition` samples. |
| `QinN_2014` | 237 | 237 | No | `cirrhosis:123`, `control:114` | 100 / 100 / 100 / 100 | CHN | Tax + PW | Clean secondary cohort (`237` subjects), smaller sample size than `YachidaS_2019`. |

## 3. Selected Cohort Specification (`YachidaS_2019`)

- **Primary Publication:** Yachida S. *et al.* (2019). *Metagenomic and metabolomic analyses reveal distinct stage-specific phenotypes of the gut microbiota in colorectal cancer.* Nature Medicine, 25, 968–976.
- **Included Binary Comparison (`n = 504` independent subjects):**
  - **Cases (`CRC`):** `n = 258` (mean age `62.7`, mean BMI `23.0`, `62.4%` male).
  - **Controls (`control` with `disease == "healthy"`):** `n = 246` (mean age `61.0`, mean BMI `22.7`, `53.3%` male).
- **Explicit Exclusions within `YachidaS_2019`:**
  - `adenoma` (`n = 67`) and `carcinoma_surgery_history` (`n = 40`): excluded to preserve a well-defined primary CRC vs. healthy contrast without merging intermediate or post-surgical phenotypes.
  - `control` with `disease == "few_polyps"` (`n = 5`): excluded so the control group consists strictly of colonoscopy-verified `healthy` subjects.
- **Documented Limitation:** `antibiotics_current_use` is `NA` across `sampleMetadata` for `YachidaS_2019`, so antibiotic exposure cannot be adjusted directly using the curated Bioconductor metadata table.
