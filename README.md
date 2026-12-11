# GutFunction Atlas

**An Explainable Framework for Comparative Taxonomic and Functional Profiling of the Human Gut Microbiome**

> **Research & Independence Disclaimer:** GutFunction Atlas is an independent, exploratory computational biology research prototype. It is **not** clinically validated, does **not** diagnose disease, and is **not** affiliated with Tata Consultancy Services (TCS). While inspired by publicly documented TCS Research direction (*Leveraging Microbial Functions to Monitor and Improve Gut Health*), it uses **zero** proprietary TCS datasets, knowledge bases, or algorithms.

---

## 1. Research Motivation & Central Question

Microbiome studies traditionally rely on taxonomic abundance profiling ("who is present?"), yet unrelated bacterial taxa frequently share core biochemical functions (**functional redundancy**). Inspired by the functional-profiling paradigm discussed in TCS Research's public white paper, this project isolates and empirically tests a focused computational question:

> **Can microbial functional pathway profiles (HUMAnN3 / MetaCyc) provide complementary or improved predictive information over taxonomic abundance profiles (MetaPhlAn3) when distinguishing gut-health phenotypes?**

Three feature representations are compared on the **exact same independent subjects**, using identical preprocessing invariants and cross-validation splits:
1. **Model A (Taxonomy Only):** Species-level MetaPhlAn3 relative abundances (`714` raw species; `205` at $\ge 10\%$ prevalence).
2. **Model B (Functional Pathways Only):** Unstratified HUMAnN3 MetaCyc pathway abundances (`505` community pathways after separating `30,197` taxon-stratified rows and `589` technical `UNMAPPED`/`UNINTEGRATED` rows; `409` at $\ge 10\%$ prevalence).
3. **Model C (Combined):** Joint taxonomic + functional profiles processed through **modality-separate** Centered Log-Ratio (CLR) `ColumnTransformer` branches.

---

## 2. Dataset Source & Cohort Selection (`curatedMetagenomicData`)

All data are retrieved reproducibly from Bioconductor [`curatedMetagenomicData`](https://bioconductor.org/packages/release/data/experiment/html/curatedMetagenomicData.html) (`v3.22.0`, `22,588` total samples across `93` studies; `21,030` stool samples across `86` studies).

After auditing candidate cohorts (including IBD cohorts `NielsenHB_2014`, `HMP_2019_ibdmdb`, `VilaAV_2018`, `LiJ_2014`, and `IjazUZ_2017`; see [DATASET_SELECTION.md](docs/DATASET_SELECTION.md)), **`YachidaS_2019`** (colorectal cancer vs. healthy controls, Japan) was selected as the primary cohort:
- **Sample Size & Independence:** `504` independent subjects (`258` CRC cases vs. `246` colonoscopy-verified healthy controls; zero repeated measures).
- **Confounder Control:** Single country (`JPN`), matched age (`62.7 ± 9.6` vs. `61.0 ± 12.5` years, $p = 0.394$) and BMI (`23.0 ± 3.3` vs. `22.7 ± 3.1`, $p = 0.191$), `100%` age/sex and `99.8%` BMI completeness.
- **Documented Limitation:** `antibiotics_current_use` is `100%` missing (`NA`) in `curatedMetagenomicData` metadata for `YachidaS_2019`.

---

## 3. Repository Architecture

```text
GutFunction-Atlas/
├── config/config.yaml                # Cohort, preprocessing, statistical & ML configuration
├── scripts/
│   ├── 01_inspect_metadata.R         # Stage A: Audit all curatedMetagenomicData stool studies
│   ├── 02_select_cohort.R            # Stage A2: Subject-level cohort comparison report
│   ├── 03_extract_metagenomic_data.R # Stage B: Aligned R/Bioconductor extraction via returnSamples()
│   └── 04_run_pipeline.py            # Stages C–7: QC, diversity, stats, ML CV, XAI, figures
├── src/gutfunction/
│   ├── config.py                     # YAML config loader
│   ├── data/loader.py                # Alignment checks & subject deduplication
│   ├── preprocessing/qc.py           # Pathway partitioning, PrevalenceFilter, CLRTransformer
│   ├── analysis/
│   │   ├── diversity.py              # Alpha diversity, Aitchison/Bray-Curtis PCoA, PERMANOVA
│   │   └── plots.py                  # Publication figures
│   ├── statistics/differential.py    # Mann-Whitney U, Cliff's delta, BH FDR, covariate OLS
│   ├── models/experiment.py          # Leakage-safe CV across Model A, B, and C
│   ├── evaluation/metrics.py         # ROC-AUC, PR-AUC, F1, sensitivity, specificity
│   └── explainability/interpret.py   # Held-out CV permutation importance & SHAP
├── app/streamlit_app.py              # 10-section interactive research dashboard
├── notebooks/                        # Exploration & interpretation notebooks (01–04)
├── results/                          # Actual generated figures, metrics, and audit reports
├── tests/                            # Pytest unit test suite (10 passing tests)
└── docs/                             # Methodology, data dictionary, limitations, interview guide
```

---

## 4. Key Empirical Results (`YachidaS_2019`, `n = 504`)

### Biological Feature Partition & QC
- Raw HUMAnN3 `pathway_abundance` (`31,291` columns) decomposes into **`505` unstratified MetaCyc pathways** (`2.64%` of total matrix mass; sample sum `0.0230–0.0748`), **`30,197` taxon-stratified rows** (`1.45%`), and **`589` technical `UNMAPPED`/`UNINTEGRATED` rows** (`95.91%`).

### Statistical & Diversity Analysis
- **Beta Diversity (PERMANOVA, `999` permutations):** Taxonomic Aitchison distance shows statistically significant community separation ($R^2 = 0.0055$, $F = 2.79$, $p = 0.001$), whereas unstratified pathway Aitchison distance does not ($R^2 = 0.0021$, $F = 1.08$, $p = 0.292$).
- **Differential Abundance (Benjamini–Hochberg `FDR < 0.05`):**
  - **Taxonomy (`205` tested species):** **`24` FDR-significant species**, led by CRC-enriched oral pathobionts *Gemella morbillorum* ($q = 7.49 \times 10^{-9}$, Cliff's $\delta = +0.234$), *Parvimonas micra* ($q = 9.73 \times 10^{-8}$, $\delta = +0.244$), *Peptostreptococcus stomatis* ($q = 2.23 \times 10^{-7}$), *Solobacterium moorei* ($q = 1.45 \times 10^{-6}$), and *Fusobacterium nucleatum* ($q = 2.12 \times 10^{-5}$), alongside CRC-depleted butyrate producers *Roseburia faecis* ($q = 0.0049$, $\delta = -0.179$) and *Faecalibacterium prausnitzii* ($q = 0.0376$, $\delta = -0.150$).
  - **Functional Pathways (`409` tested unstratified pathways):** **`0` pathways passed `FDR < 0.05`** (lowest $q = 0.0653$ for `GOLPDLCAT-PWY: superpathway of glycerol degradation to 1,3-propanediol`, raw $p = 1.60 \times 10^{-4}$; `P163-PWY: L-lysine fermentation to acetate and butanoate`, raw $p = 0.0014$, $q = 0.1237$).

### Leakage-Safe Comparative Machine Learning (`15` Splits: `5 folds × 3 repeats`)

| Feature Set | Classifier | ROC-AUC (Mean ± SD) | PR-AUC (Mean ± SD) | Paired $\Delta$ ROC-AUC vs. Taxonomy |
| --- | --- | ---: | ---: | ---: |
| **Model A: Taxonomy Only** | `HistGradientBoosting` | **0.7095 ± 0.0524** | **0.7388 ± 0.0491** | — |
| **Model A: Taxonomy Only** | `LogisticRegression` | 0.6930 ± 0.0419 | 0.7384 ± 0.0375 | — |
| **Model A: Taxonomy Only** | `RandomForest` | 0.6842 ± 0.0378 | 0.7193 ± 0.0351 | — |
| **Model B: Pathways Only** | `HistGradientBoosting` | 0.5831 ± 0.0625 | 0.6006 ± 0.0563 | `-0.1264` ($p = 6.96 \times 10^{-5}$) |
| **Model B: Pathways Only** | `LogisticRegression` | 0.5699 ± 0.0585 | 0.5836 ± 0.0517 | `-0.1232` ($p = 1.80 \times 10^{-5}$) |
| **Model C: Combined** | `HistGradientBoosting` | 0.6731 ± 0.0537 | 0.7001 ± 0.0578 | `-0.0364` ($p = 0.0059$) |
| **Model C: Combined** | `LogisticRegression` | 0.6678 ± 0.0391 | 0.6970 ± 0.0410 | `-0.0252` ($p = 0.0049$) |

**Core Empirical Finding:** On CRC stool metagenomes, **species-level taxonomy significantly outperforms unstratified community pathways**, and naive early concatenation (`Model C`, `615.8` features) degrades generalization slightly relative to `Model A` (`206.6` features). Biologically, low-abundance oral pathobionts drive taxonomic discrimination while community-wide housekeeping pathways exhibit strong functional redundancy; statistically, tripling dimensionality with low-SNR pathways increases variance on `n = 504` subjects.

### Explainable AI (`Model C`, `HistGradientBoosting`)
- **Modality Attribution:** Taxonomic features (`204` active) account for **`59.99%` of total held-out `|SHAP|`** (average `0.0171`/feature) and **`10/10` top permutation-importance features**, vs. **`40.01%`** for pathways (`408` active, average `0.0057`/feature).

---

## 5. Installation & Execution (Windows)

### Prerequisites
- **Python 3.12.6** (`pip install -r requirements.txt` or `conda env create -f environment.yml`)
- **R 4.6.2** with user package library (e.g. `C:\Users\simi\AppData\Local\R\win-library\4.6`) and Bioconductor `3.24` (`curatedMetagenomicData` `3.22.0`, `dplyr`, `tidyr`, `readr`, `jsonlite`, `yaml`, see `r_packages_lock.json`).

### Reproduce End-to-End
```powershell
# 1. Stage A: Audit all curatedMetagenomicData stool cohorts & compare candidates
& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" scripts/01_inspect_metadata.R
& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" scripts/02_select_cohort.R

# 2. Stage B: Extract aligned YachidaS_2019 taxonomy + pathway tables
& "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" scripts/03_extract_metagenomic_data.R

# 3. Stages C–7: QC, diversity, differential stats, leakage-safe ML, XAI & figures
python -u scripts/04_run_pipeline.py

# 4. Run automated software tests
pytest -v

# 5. Launch interactive Streamlit dashboard
streamlit run app/streamlit_app.py
```

---

## 6. Documentation & Interview Materials
- [Research Motivation](docs/RESEARCH_MOTIVATION.md)
- [Dataset Selection Report](docs/DATASET_SELECTION.md)
- [Data Dictionary](docs/DATA_DICTIONARY.md)
- [Methodology](docs/METHODOLOGY.md)
- [Model Card](docs/MODEL_CARD.md)
- [Limitations](docs/LIMITATIONS.md)
- [Literature Review & References](docs/LITERATURE_REVIEW.md)
- [Scientific & Computational Learning Guide](docs/LEARNING_GUIDE.md)
- [Interview Preparation Guide (30+ Q&A)](docs/INTERVIEW_GUIDE.md)
- [Mock Interview & 5-Minute Demo Script](docs/MOCK_INTERVIEW_SCRIPT.md)

## 7. References
1. Pasolli E. *et al.* (2017). Accessible, curated metagenomic data through ExperimentHub. *Nature Methods*, 14(11), 1023–1024. DOI: `10.1038/nmeth.4468`.
2. Beghini F. *et al.* (2021). Integrating taxonomic, functional, and strain-level profiling of diverse microbial communities with bioBakery 3. *eLife*, 10:e65088. DOI: `10.7554/eLife.65088`.
3. Yachida S. *et al.* (2019). Metagenomic and metabolomic analyses reveal distinct stage-specific phenotypes of the gut microbiota in colorectal cancer. *Nature Medicine*, 25(6), 968–976. DOI: `10.1038/s41591-019-0458-7`.
4. Aitchison J. (1982). The Statistical Analysis of Compositional Data. *JRSS-B*, 44(2), 139–160. DOI: `10.1111/j.2517-6161.1982.tb01195.x`.
5. Benjamini Y. & Hochberg Y. (1995). Controlling the False Discovery Rate. *JRSS-B*, 57(1), 289–300. DOI: `10.1111/j.2517-6161.1995.tb02031.x`.
6. Anderson M. J. (2001). A new method for non-parametric multivariate analysis of variance. *Austral Ecology*, 26(1), 32–46. DOI: `10.1046/j.1442-9993.2001.01070.x`.
7. TCS Research. *Leveraging Microbial Functions to Monitor and Improve Gut Health*. [White Paper](https://www.tcs.com/what-we-do/research/white-paper/improving-gut-health-using-microbial-functions).
