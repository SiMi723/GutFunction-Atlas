# Interview Preparation Guide — TCS Research & Innovation (Research Engineer)

**Target Interview:** 14 December 2026 | **Preferred Areas:** Life Sciences & Deep Learning / AI  
**Candidate Profile Bridge:** B.Tech Biotechnology (MNNIT Allahabad), IMSc Chennai research internship, computational pathology / medical image analysis (U-Net++, YOLOv8), statistical modelling, causal inference, NLP, predictive modelling (Python, C++, SQL, PyTorch, TensorFlow).

---

## 0. Connecting Your Profile to GutFunction Atlas & TCS Research

How to weave your background into one cohesive Research Engineer narrative:
- **Biotechnology + Computational Biology:** Your B.Tech in Biotechnology lets you interpret MetaCyc pathways, SCFA/butyrate fermentation, and oral pathobiont translocation biologically rather than treating features as anonymous columns.
- **IMSc Chennai + Causal Inference & Statistical Modelling:** Just as causal inference demands explicit confounder auditing before fitting models, here you audited `86` stool studies in `curatedMetagenomicData` and *rejected* `NielsenHB_2014` because country (`ESP` vs. `DNK`), age, and BMI were completely confounded with IBD status—then verified unadjusted signals with age/sex/BMI-adjusted CLR OLS models.
- **Computational Pathology (U-Net++, YOLOv8) -> Multi-Modal Microbiome AI:** In histopathology, leakage happens at the *patient/slide* level if patches from one WSI enter both train and test; in metagenomics, leakage happens across *repeated samples per subject* and *global CLR/prevalence normalization*. You enforced the same patient-level split hygiene (`StratifiedGroupKFold` / `RepeatedStratifiedKFold`, in-fold `ColumnTransformer`).

---

## A. Project Explanations

### 30-Second Explanation
> "GutFunction Atlas is an independent computational biology framework I built to test whether microbial metabolic pathways from shotgun metagenomics add predictive value beyond species-level taxonomy when distinguishing gut-health phenotypes. Inspired by TCS Research's functional microbiome direction, I audited 86 stool cohorts in Bioconductor `curatedMetagenomicData`, selected 504 independent Japanese subjects (`YachidaS_2019`, 258 CRC vs. 246 healthy), and built a leakage-safe R + Python pipeline comparing taxonomy, unstratified HUMAnN3 pathways, and combined profiles with SHAP explainability and an interactive Streamlit dashboard. Empirically, species taxonomy outperformed unstratified pathways (`0.710` vs. `0.583` ROC-AUC), showing how functional redundancy and rare oral pathobionts shape microbiome signal."

### 60-Second Explanation
> "While microbiome studies often assume functional pathway profiling will outperform taxonomy due to functional redundancy across species, I wanted to test that empirically on public data without leakage or confirmation bias. After auditing 86 stool studies in `curatedMetagenomicData`, I rejected IBD cohorts like `NielsenHB_2014` due to severe country confounding and `HMP_2019_ibdmdb` due to small control count (`n=27`) and heavy repeated sampling, selecting `YachidaS_2019` (`n=504` independent subjects, matched age/BMI, single country `JPN`). I separated HUMAnN3's `31,291` columns into `505` unstratified community pathways, `30,197` stratified contributions, and `589` `UNMAPPED`/`UNINTEGRATED` bins (`95.9%` of raw mass), applied modality-separate CLR transforms inside each CV fold, and compared Logistic Regression, Random Forest, and HistGradientBoosting across identical 15-split evaluations. Taxonomy achieved `0.7095` ROC-AUC (`24` FDR-significant species including *Gemella morbillorum* and *Fusobacterium nucleatum*), whereas unstratified pathways achieved `0.5831` (`0` FDR-significant pathways), and naive early concatenation dropped AUC to `0.6731`—highlighting functional redundancy and curse-of-dimensionality effects."

### Five-Minute Technical Explanation
1. **Motivation & Scope (`0:00–0:45`):** Frame the biological question (taxonomy vs. functional potential, inspired by TCS Research's white paper while remaining strictly independent with public data).
2. **Cohort Audit & Confounder Hygiene (`0:45–1:45`):** Explain `sampleMetadata` audit across `22,588` samples / `86` stool studies; why `NielsenHB_2014` (`ESP` vs. `DNK` confounding), `VilaAV_2018` (`0` controls), and `HMP_2019_ibdmdb` (`27` control subjects) were rejected; why `YachidaS_2019` (`258` CRC vs. `246` healthy, zero repeated measures, `JPN`) was selected and what its limitations are (`antibiotics_current_use` 100% missing).
3. **Bioinformatics & Compositional Preprocessing (`1:45–2:45`):** Explain `returnSamples()` alignment, partitioning HUMAnN3's `31,291` features into `505` unstratified pathways vs. `30,197` stratified (`|`) and `589` technical bins, and why `ColumnTransformer` computes separate CLR transforms per modality strictly inside training folds.
4. **Statistical & ML Results (`2:45–4:00`):** Contrast PERMANOVA (`p=0.001` taxonomy vs. `p=0.292` pathways), `24` FDR-significant species vs. `0` FDR pathways, and 15-split CV results (`0.7095` vs. `0.5831` vs. `0.6731`, paired $p < 0.01$). Explain *why* the hypothesis turned out this way.
5. **Explainability, Software Engineering & Next Steps (`4:00–5:00`):** Summarize CV permutation importance (`10/10` top features taxonomic) and SHAP (`59.99%` taxonomy vs. `40.01%` pathways), pytest suite (`10` passing tests), Streamlit dashboard, and next directions (KO/gene-family embeddings, stratified pathobiont-pathway interactions, late fusion).

### Detailed Architecture Walkthrough
- **Stage A/B (R `4.6.2` + Bioconductor `3.24`):** `01_inspect_metadata.R` -> `02_select_cohort.R` -> `03_extract_metagenomic_data.R` using `sampleMetadata`, `curatedMetagenomicData()`, and `returnSamples()` with strict ID intersection and ordering checks.
- **Stage C–7 (Python `3.12.6`, `src/gutfunction/`):**
  - `data/loader.py`: Enforces zero duplicate samples, zero silent drops, subject-level deduplication.
  - `preprocessing/qc.py`: `partition_pathway_features()`, `PrevalenceFilter`, `CLRTransformer` (`sklearn` `BaseEstimator/TransformerMixin` with `get_feature_names_out()`).
  - `analysis/diversity.py` & `statistics/differential.py`: Alpha/beta diversity, PCoA, PERMANOVA, Mann–Whitney $U$, Cliff's $\delta$, BH FDR, and complete-case OLS sensitivity check (`age + gender + BMI`).
  - `models/experiment.py` & `explainability/interpret.py`: Leakage-safe `ColumnTransformer` + `GridSearchCV` outer CV loop, CV permutation importance, held-out SHAP.
- **Presentation & QA:** `app/streamlit_app.py` (10 interactive sections) + `tests/` (`10` pytest tests).

---

## D. Research Thinking Questions

1. **Why select `YachidaS_2019` over an IBD cohort?**
   Empirical cohort auditing showed `VilaAV_2018` lacked controls (`0`), `NielsenHB_2014` had near-complete geographic/age/BMI separation (`ESP` IBD vs. `DNK` controls), and `HMP_2019_ibdmdb` had only `27` independent controls with `12.5x` repeated sampling and differential antibiotic exposure. `YachidaS_2019` offered `504` independent subjects (`258` CRC vs. `246` healthy) in one country (`JPN`) with matched age (`p=0.39`) and BMI (`p=0.19`).
2. **Why compare Model A, Model B, and Model C?**
   To isolate whether pathway features provide standalone predictive power (`Model B`) or incremental value beyond species (`Model C - Model A`) under identical subjects and CV splits.
3. **Alternative explanations for taxonomy outperforming pathways:**
   (a) *Biological:* Functional redundancy buffers community-wide pathways while rare oral pathobionts (`0.01–0.04%`) drive CRC signal; (b) *Technical:* `95.9%` of raw pathway mass is `UNMAPPED`/`UNINTEGRATED`, meaning unannotated genes of CRC-associated taxa are lost before pathway integration; (c) *Statistical:* Concatenating `409` noisy features to `207` informative features worsens the $p/n$ ratio for trees and L2 models.
4. **How does this differ from TCS's publication?**
   TCS's white paper describes a broad proprietary clinical/wellness framework (curated commensal/pathogenic knowledge bases, longitudinal gut health scoring, probiotic/FMT intervention design). GutFunction Atlas is an independent, reproducible open-source benchmark testing one foundational hypothesis on public Bioconductor data.

---

## E. 32 Technical Interview Questions & Answers (with Follow-Ups)

1. **Why did you check `curatedMetagenomicData` metadata before picking a disease?**
   *Answer:* Study names do not guarantee valid experimental design. Auditing `sampleMetadata` caught `VilaAV_2018` (0 controls) and `NielsenHB_2014` (country confounding).
   *Follow-up:* What if you had pooled multiple IBD cohorts? *Pushback:* Pooling without study-effect harmonization introduces massive batch/extraction-kit confounding (`DNA_extraction_kit`, `sequencing_platform`).

2. **Explain the difference between `sample_id` and `subject_id` in microbiome ML.**
   *Answer:* One subject can contribute multiple longitudinal stool samples. Splitting randomly by `sample_id` leaks subject-specific baseline flora across train/test and inflates AUC.
   *Follow-up:* How did your code handle repeated measures? *Answer:* `loader.py` supports deterministic baseline selection and `experiment.py` switches automatically to `StratifiedGroupKFold(groups=subject_id)`.

3. **Why exclude `adenoma` (`n=67`), `carcinoma_surgery_history` (`n=40`), and `few_polyps` (`n=5`) in `YachidaS_2019`?**
   *Answer:* Mixing pre-malignant adenomas or post-surgery patients into either CRC or healthy blurs the binary contrast. Excluding them keeps `258` primary CRC vs. `246` colonoscopy-healthy controls.
   *Follow-up:* Could multi-class staging be done? *Answer:* Yes, as future ordinal/multi-class work (`healthy -> adenoma -> CRC`).

4. **What do the `31,291` columns in HUMAnN3 `pathway_abundance` actually represent?**
   *Answer:* `505` unstratified MetaCyc community pathways, `30,197` taxon-stratified contributions (`|`), and `589` technical `UNMAPPED`/`UNINTEGRATED` rows (`95.91%` of raw matrix sum).
   *Follow-up:* Why not feed all `31,291` columns into Random Forest? *Answer:* Double-counting unstratified totals alongside stratified rows causes severe multicollinearity and $p \gg n$ overfitting (`31,291` features on `504` samples).

5. **Does HUMAnN3 `pathway_abundance` measure metabolic activity or gene expression?**
   *Answer:* Neither—it measures **metagenomic DNA functional potential** (normalized gene-family coverage). Actual expression requires metatranscriptomics and flux requires metabolomics.

6. **Why did your `tax_sum_range` span `92.41–100.0` instead of identically `100.0`?**
   *Answer:* Using `rownames = "short"` in `returnSamples()` dropped 4 MetaPhlAn species complexes/groups lacking NCBI species resolution (`Streptococcus_anginosus_group`, etc.) and 9 taxa without `rowTree` matches.
   *Follow-up:* How would you retain 100%? *Answer:* Extract with `rownames = "long"` and parse species/complex strings explicitly.

7. **Why are microbiome abundances compositional, and what goes wrong with Pearson correlation on raw relative abundances?**
   *Answer:* Samples live on a simplex with fixed or arbitrary library sum. Increasing one dominant taxon forces others downward mathematically, inducing spurious negative correlations and invalidating Euclidean distances.

8. **Write the CLR formula and explain why you didn't pool taxonomy and pathways into one CLR.**
   *Answer:* $\text{CLR}(x_i) = \log(x_i+\epsilon) - \frac{1}{D}\sum_j \log(x_j+\epsilon)$. Taxonomic percentages (`0–100`) and unstratified pathway proportions (`0.023–0.075`) have different denominators and scales; pooling them distorts the geometric mean. Our `ColumnTransformer` computes separate CLR transforms per modality.

9. **Why estimate the CLR pseudocount $\epsilon$ inside each training fold?**
   *Answer:* Computing `0.5 * min(x > 0)` or filtering `< 10%` prevalence on the full dataset leaks test-set presence/minimum values into training folds.

10. **Why did `pathway_unstratified` sums range from `0.0230` to `0.0748`?**
    *Answer:* Because `curatedMetagenomicData` normalizes `UNMAPPED + UNINTEGRATED + unstratified_pathways` together (`~1.0` total), so unstratified pathways represent only the `~2.3%–7.5%` fraction of reads successfully mapped and integrated into MetaCyc pathways.

11. **Why use Mann–Whitney $U$ and Cliff's $\delta$ instead of a two-sample $t$-test?**
    *Answer:* Microbiome abundances are heavily zero-inflated and right-skewed; Mann–Whitney $U$ is rank-based and distribution-free, and Cliff's $\delta \in [-1, 1]$ is scale-invariant and directly interpretable.

12. **How does Benjamini–Hochberg FDR differ from Bonferroni correction?**
    *Answer:* Bonferroni controls Family-Wise Error Rate ($P(\text{any FP}) \le \alpha$), severely underpowering `409` pathway tests. BH controls the expected proportion of false positives among discoveries ($q < 0.05$).

13. **Why did `24` species pass `FDR < 0.05` while `0` unstratified pathways passed?**
    *Answer:* Functional redundancy keeps housekeeping pathways conserved across CRC and controls, rare oral pathobionts (`0.01–0.04%` abundance) are diluted in community pathway totals, and `409` pathways face a harsher BH penalty than `205` species.

14. **Wait—didn't `P163-PWY: L-lysine fermentation to acetate and butanoate` have raw $p = 0.0014$? Why isn't it reported as significant?**
    *Answer:* After BH correction across `409` tests, `q = 0.1237` (`> 0.05`). Reporting raw $p$-values as discoveries would be p-hacking; we report it honestly as a suggestive nominal trend.

15. **Name the top biological CRC species recovered and their biological plausibility.**
    *Answer:* Enriched oral-origin pathobionts *Gemella morbillorum*, *Parvimonas micra*, *Peptostreptococcus stomatis*, *Solobacterium moorei*, and *Fusobacterium nucleatum* (all surviving age/sex/BMI adjustment); depleted commensal butyrate producers *Roseburia faecis* and *Faecalibacterium prausnitzii*.

16. **How did you check for demographic confounding in `YachidaS_2019`?**
    *Answer:* Baseline balance tests showed matched age ($p=0.394$) and BMI ($p=0.191$) and slight sex imbalance ($62.4\%$ vs. $53.3\%$ male, $\chi^2\ p=0.047$). We ran complete-case OLS on CLR values adjusting for `age + gender + BMI`, confirming top oral pathobionts remained FDR-significant (`adj_q < 0.01`).

17. **Why did PERMANOVA show $p=0.001$ for taxonomy yet $R^2$ was only `0.0055`?**
    *Answer:* With `n=504`, even subtle multivariate centroid shifts are statistically detectable ($p=0.001$), while inter-individual gut microbiome variance across humans (`99.4%`) dominates disease variance (`0.55%`)—a classic microbiome reality explaining why ROC-AUC is `~0.71` rather than `0.99`.

18. **Why does PR-AUC matter especially in clinical screening, even though `YachidaS_2019` is balanced (`51.2%`)?**
    *Answer:* In real CRC screening, prevalence is low (`~1–5%`), where ROC-AUC can look deceptively high due to huge true-negative counts, while PR-AUC exposes high false-positive rates via precision drop.

19. **Why did `HistGradientBoosting` (`0.7095`) beat `RandomForest` (`0.6842`) and slightly beat `LogisticRegression` (`0.6930`) on taxonomy?**
    *Answer:* Tree boosting captures non-linear zero-vs-nonzero threshold jumps (oral pathobionts are absent in `~70–85%` of controls and present at low levels in CRC) with L2 leaf regularization, whereas linear LR assumes monotonic log-odds in CLR space.

20. **Why did `Model C (Combined)` perform slightly *worse* (`0.6731`) than `Model A (Taxonomy)` (`0.7095`)?**
    *Answer:* Naive early concatenation expanded dimensionality from `206.6` to `615.8` features (`> n_train = 403`) by adding `~409` low-SNR pathways, increasing variance and diluting split selection (paired $t$-test $p=0.0059$).

21. **How could you fix Model C's degradation in future experiments without cheating?**
    *Answer:* Inside training folds: (a) late fusion / stacked meta-learner combining out-of-fold probability predictions from Model A and Model B; (b) modality-specific L1/ElasticNet feature selection; (c) testing KEGG Orthologs (`gene_families`) or taxon-stratified pathobiont-pathway features instead of coarse unstratified pathways.

22. **Why run `GridSearchCV` *inside* each outer CV fold rather than tuning hyperparameters once across 15 splits?**
    *Answer:* Selecting hyperparameters using outer CV test scores leaks validation information into model selection (optimism bias). Nested inner CV keeps outer test folds strictly untouched.

23. **Explain the difference between permutation importance on training data vs. held-out CV folds.**
    *Answer:* Training-set permutation importance reflects features the model memorized (overfitting), especially in high-dimensional trees. Computing permutation importance on held-out folds measures genuine out-of-sample predictive reliance.

24. **Why did `Taxonomy` get `59.99%` of total `|SHAP|` while `Pathways` still got `40.01%`, even though Pathways had `0/10` top permutation features?**
    *Answer:* There are twice as many pathway features (`408` vs. `204`), so small noisy SHAP contributions across 408 pathways sum to `40%` (`0.0057` mean per feature vs. `0.0171` per species). Out-of-sample permutation importance cleanly exposes that individual pathways contribute little generalization gain (`0` in top 10).

25. **Why can a feature have high SHAP importance yet fail univariate `FDR < 0.05` (or vice versa)?**
    *Answer:* Tree models exploit conditional/interaction splits or correlated surrogates, whereas univariate tests evaluate marginal rank differences; conversely, collinear features split SHAP credit between them. Importance $\neq$ significance $\neq$ causality.

26. **How would your causal inference background (IMSc/stat modeling) apply if this project continued?**
    *Answer:* Observational cross-sectional metagenomics suffers from reverse causation (tumor bleeding/inflammation alters *Fusobacterium*/*Gemella* niches) and unmeasured confounding (antibiotics, diet, PPIs). Next steps would include propensity-score weighting/matching, longitudinal pre-diagnostic cohorts, or Mendelian randomization / gnotobiotic validation.

27. **How does your computational pathology experience (U-Net++, YOLOv8) relate to microbiome ML?**
    *Answer:* Both involve noisy high-dimensional biological measurements with patient-level clustering, class imbalance, domain/batch shift across hospitals/countries, and strict need for explainability before clinical trust.

28. **If asked to build a Deep Learning model here, would you use a Transformer or CNN on `n=504`?**
    *Answer:* Not naively—on tabular `n=504, p=615`, heavily parameterized neural nets overfit compared to regularized linear models and GBDTs. Deep learning becomes compelling when scaling across `~15,000` `curatedMetagenomicData` samples (e.g., self-supervised taxonomic/pathway foundation embeddings or phylogenetic tree-structured GNNs).

29. **What happens if a test sample has all-zero abundance in a feature, or unseen species?**
    *Answer:* `PrevalenceFilter` drops features unseen/rare in the training fold; `CLRTransformer` uses the training-fold $\epsilon$ so `log(0 + eps)` is always finite without touching test-fold statistics.

30. **Why did you archive `UNMAPPED` and `UNINTEGRATED` separately instead of dropping them silently?**
    *Answer:* High `UNMAPPED` rates reflect reference database gaps or host/novel DNA; auditing them (`95.91%` raw mass) ensures transparency about how much sequencing information actually reaches pathway reconstruction.

31. **What would change if you deployed this as a clinical tool today?**
    *Answer:* You **cannot** deploy it clinically today: `0.71` ROC-AUC in one Japanese cohort is far below clinical utility, lacks calibration against FIT/colonoscopy, lacks antibiotic metadata, and has no external multi-ethnic validation.

32. **What is the single strongest engineering takeaway from building GutFunction Atlas?**
    *Answer:* Scientific integrity means designing experiments that can **falsify** your initial excitement: enforcing zero-leakage validation, auditing confounders before modeling, and reporting honestly when pathways do not beat taxonomy.
