# Model Card — GutFunction Atlas Predictive Comparison

## 1. Model Details & Intended Use
- **Framework:** Exploratory comparative benchmark across three representations (`Model A: Taxonomy Only`, `Model B: Pathways Only`, `Model C: Combined`) and three classifier families (`LogisticRegression` L2, `RandomForestClassifier`, `HistGradientBoostingClassifier`).
- **Training Cohort:** `YachidaS_2019` (`curatedMetagenomicData` v3.22.0), `n = 504` independent Japanese stool metagenomes (`258` CRC cases vs. `246` colonoscopy-verified healthy controls; positive prevalence `51.19%`).
- **Intended Use:** Scientific hypothesis testing of whether HUMAnN3 metabolic pathway profiles complement or improve upon MetaPhlAn3 species profiles. **Not intended for clinical diagnosis, screening, or patient management.**

## 2. Evaluation Protocol
- **Validation Scheme:** `RepeatedStratifiedKFold(n_splits=5, n_repeats=3)` (`15` evaluation splits) on independent subjects, with identical splits across all feature representations.
- **Leakage Prevention:** Prevalence filtering (`>= 10%`), modality-separate CLR pseudocount/transformation, standardization (for Logistic Regression), and 2-fold inner `GridSearchCV` hyperparameter tuning are all executed strictly inside each outer training fold.

## 3. Quantitative Performance (`15` Outer Splits, Mean ± SD)

| Feature Set | Model | Features (Mean) | ROC-AUC | PR-AUC | F1 | Sensitivity | Specificity |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Model A: Taxonomy Only | `hist_gradient_boosting` | 206.6 | **0.7095 ± 0.0524** | **0.7388 ± 0.0491** | **0.6481 ± 0.0477** | **0.6305 ± 0.0704** | **0.6735 ± 0.0724** |
| Model A: Taxonomy Only | `logistic_regression` | 206.6 | 0.6930 ± 0.0419 | 0.7384 ± 0.0375 | 0.6259 ± 0.0675 | 0.6139 ± 0.0893 | 0.6438 ± 0.0512 |
| Model A: Taxonomy Only | `random_forest` | 206.6 | 0.6842 ± 0.0378 | 0.7193 ± 0.0351 | 0.6267 ± 0.0497 | 0.6122 ± 0.0874 | 0.6505 ± 0.0676 |
| Model B: Pathways Only | `hist_gradient_boosting` | 409.2 | 0.5831 ± 0.0625 | 0.6006 ± 0.0563 | 0.5746 ± 0.0525 | 0.5843 ± 0.0708 | 0.5327 ± 0.0889 |
| Model B: Pathways Only | `logistic_regression` | 409.2 | 0.5699 ± 0.0585 | 0.5836 ± 0.0517 | 0.5619 ± 0.0512 | 0.5586 ± 0.0827 | 0.5568 ± 0.0892 |
| Model B: Pathways Only | `random_forest` | 409.2 | 0.5430 ± 0.0572 | 0.5838 ± 0.0483 | 0.5419 ± 0.0570 | 0.5532 ± 0.0826 | 0.4959 ± 0.0642 |
| Model C: Combined | `hist_gradient_boosting` | 615.8 | 0.6731 ± 0.0537 | 0.7001 ± 0.0578 | 0.6241 ± 0.0622 | 0.6113 ± 0.0868 | 0.6424 ± 0.0716 |
| Model C: Combined | `logistic_regression` | 615.8 | 0.6678 ± 0.0391 | 0.6970 ± 0.0410 | 0.6185 ± 0.0656 | 0.6104 ± 0.1039 | 0.6315 ± 0.0648 |
| Model C: Combined | `random_forest` | 615.8 | 0.6472 ± 0.0456 | 0.6827 ± 0.0490 | 0.5958 ± 0.0486 | 0.5916 ± 0.0686 | 0.5909 ± 0.0720 |

### Paired Fold-Level Statistical Comparisons vs. Taxonomy Only
- `Pathways - Taxonomy`: `-0.1232` (`p = 1.80e-5`, LR), `-0.1412` (`p = 3.12e-7`, RF), `-0.1264` (`p = 6.96e-5`, HGB).
- `Combined - Taxonomy`: `-0.0252` (`p = 0.0049`, LR), `-0.0370` (`p = 4.16e-5`, RF), `-0.0364` (`p = 0.0059`, HGB).

## 4. Explainability Summary (`Model C: Combined`, `hist_gradient_boosting`)
- **Modality Attribution:** Taxonomy (`204` features) contributes `59.99%` of total held-out `|SHAP|` (average `0.0171` per feature) and `10/10` of the top permutation-importance features; Pathways (`408` features) contribute `40.01%` of total `|SHAP|` (average `0.0057` per feature).
- **Top Predictive Features:** *Collinsella aerofaciens*, *Gemella morbillorum*, *Parvimonas micra*, *Phocaeicola plebeius*, *Actinomyces sp. HMSC035G02*, *Roseburia intestinalis*, *Streptococcus salivarius*, *Fusobacterium nucleatum*, alongside pathways such as `P562-PWY: myo-inositol degradation I`, `PWY-5104: L-isoleucine biosynthesis IV`, and `P23-PWY: reductive TCA cycle I`.

## 5. Caveats & Ethical Considerations
- Evaluated exclusively in one Japanese cohort (`JPN`) without external validation or antibiotic/medication metadata (`100%` missing in `curatedMetagenomicData` for `YachidaS_2019`).
- Predictive feature importance does not imply causal involvement in colorectal carcinogenesis.
