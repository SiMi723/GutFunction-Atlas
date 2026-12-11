# Methodology

## 1. Research Design Overview

GutFunction Atlas tests whether microbial metabolic pathway profiles (HUMAnN3 / MetaCyc) provide complementary or superior predictive signal relative to species-level taxonomic abundance profiles (MetaPhlAn3) when distinguishing colorectal cancer (CRC, `n = 258`) from colonoscopy-verified healthy controls (`n = 246`) in the single-country Japanese stool metagenomic cohort `YachidaS_2019` (`n = 504` independent subjects).

To prevent comparison bias, **Model A (Taxonomy Only)**, **Model B (Pathways Only)**, and **Model C (Combined)** are evaluated on:
- The **exact same `504` aligned subjects**
- **Identical cross-validation folds** (`RepeatedStratifiedKFold`, 5 folds × 3 repeats = 15 evaluation splits, or `StratifiedGroupKFold` when repeated subject IDs are present)
- **Strict in-fold preprocessing** (prevalence filtering, modality-separate CLR transformation, scaling, and inner-CV hyperparameter tuning performed strictly inside each training fold)

## 2. Biological Feature Separation (Stage D)

HUMAnN3 `pathway_abundance` tables exported by `curatedMetagenomicData` contain `31,291` columns comprising three biologically distinct row classes:
1. **Technical unmapped/unintegrated bins (`UNMAPPED`, `UNINTEGRATED`, and `UNINTEGRATED|<taxon>`):** `589` columns capturing sequencing reads that failed nucleotide/protein alignment or pathway integration.
2. **Taxon-stratified pathway contributions (`<PWY>|g__...s__...`):** `30,197` columns decomposing a community pathway's abundance across individual contributing species. Treating stratified columns as independent pathways alongside unstratified totals induces severe collinearity and double-counting.
3. **Unstratified community pathways (`505` columns):** Community-level MetaCyc pathway abundances integrated across all taxa.

GutFunction Atlas isolates the **505 unstratified community pathways** for primary Model B and differential pathway testing, separately audits technical categories (`UNMAPPED`/`UNINTEGRATED`), and explicitly notes that shotgun metagenomic pathway abundance measures **genetic functional potential** (gene-copy/coverage abundance), **not** *in-vivo* RNA transcription or actual metabolite flux.

## 3. Compositional Data Handling

Both MetaPhlAn3 taxonomic relative abundances (`0–100%`, sample sum range `92.41–100.0`) and unstratified HUMAnN3 pathway abundances (sample sum range `0.0230–0.0748` of total normalized reads after excluding unmapped/unintegrated fractions) are **compositional**:
- Variation in sequencing depth or the unmapped/unintegrated fraction shifts raw magnitudes across samples.
- Applying Euclidean geometry or linear models directly to raw compositional proportions induces spurious negative correlations.

Accordingly, we apply the **Centered Log-Ratio (CLR)** transformation independently *within* each modality:

$$\text{CLR}(x_i) = \log(x_i + \epsilon) - \frac{1}{D} \sum_{j=1}^{D} \log(x_j + \epsilon)$$

where $\epsilon = 0.5 \times \min(x > 0)$ is estimated strictly from the training fold. Importantly, in **Model C (Combined)**, a `ColumnTransformer` computes taxonomic CLR and pathway CLR in **separate branches** so that taxonomic percentages and pathway proportions are never pooled into a single compositional geometric-mean denominator.

## 4. Statistical Testing & Confounder Sensitivity

- **Alpha diversity:** Observed richness, Shannon entropy, Simpson index ($1 - D$), and Pielou evenness compared between groups via two-sided Mann–Whitney $U$ tests with Cliff's $\delta$ effect size.
- **Beta diversity:** Pairwise Aitchison distance (Euclidean on CLR) and Bray–Curtis dissimilarity visualized with Principal Coordinates Analysis (PCoA) and tested via one-way PERMANOVA (`999` permutations).
- **Differential abundance:** On features passing `>= 10%` cohort prevalence, two-sided Mann–Whitney $U$ tests are paired with Cliff's $\delta$, raw $\log_2$ fold change, CLR mean difference with 95% bootstrap confidence intervals (`500` resamples), and Benjamini–Hochberg false discovery rate (`FDR < 0.05`).
- **Covariate sensitivity check:** Complete-case OLS regression on CLR-transformed abundance (`CLR ~ phenotype + age + gender + BMI`) checks whether unadjusted differential signals persist after accounting for available demographic covariates.

## 5. Leakage-Safe Comparative Modeling & Explainability

Three classifier families (`LogisticRegression` with L2 regularization and `class_weight="balanced"`, `RandomForestClassifier`, and `HistGradientBoostingClassifier`) are tuned inside each outer training fold via inner `GridSearchCV` optimizing `roc_auc`. Generalization is summarized across all 15 outer test splits via **ROC-AUC**, **PR-AUC** (essential under class imbalance because PR-AUC focuses on precision among positive predictions rather than rewarding abundant true negatives), F1, precision, recall (sensitivity), and specificity, plus paired fold-level $t$-tests comparing Models B and C against Model A.

Model interpretation combines **out-of-sample CV permutation importance** (ROC-AUC drop on held-out folds) and **held-out SHAP values** (`LinearExplainer` or `TreeExplainer`), decomposing Model C's attributions into taxonomic vs. pathway shares. Predictive importance is interpreted strictly as statistical association within this cohort, not causal disease mechanism.
