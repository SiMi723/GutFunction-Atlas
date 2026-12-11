# Mock Interview & 5-Minute Project Demonstration Script

## Part I — 5-Minute Live Demonstration Script (For Screen Share / Walkthrough)

**Minute 0:00–0:45 | Problem Framing (`README.md` & Streamlit Section 1)**
- Show `README.md` or Streamlit **Section 1 (Project Overview)**.
- Say: *"Inspired by TCS Research's public white paper on functional gut microbiome profiling, I built GutFunction Atlas to empirically test whether HUMAnN3 metabolic pathways improve upon or complement MetaPhlAn3 species profiles—using public Bioconductor data and strict leakage controls."*

**Minute 0:45–1:45 | Cohort Selection & Confounder Hygiene (Streamlit Section 2 & `DATASET_SELECTION.md`)**
- Open **Section 2 (Cohort Overview)** and point to `cohort_comparison_report.csv`.
- Say: *"Before modeling, I audited 86 stool studies in `curatedMetagenomicData`. I rejected IBD cohorts like `NielsenHB_2014` because 100% of IBD cases were Spanish while 75% of controls were Danish, and `HMP_2019_ibdmdb` because it had only 27 independent control subjects. I selected `YachidaS_2019`: 504 independent Japanese subjects (258 CRC vs. 246 healthy), balanced age and BMI, zero repeated measures."*

**Minute 1:45–2:45 | Bioinformatic Rigor & Statistics (Sections 4, 5, 6)**
- Switch to **Section 4 (Functional Pathway Profiling)** and **Section 5 (Differential Abundance)**.
- Say: *"HUMAnN3 exports 31,291 rows mixing unstratified pathways, taxon-stratified rows, and `UNMAPPED`/`UNINTEGRATED` bins (95.9% of raw mass). I isolated the 505 unstratified pathways and computed modality-separate CLR transforms. Statistically, 24 species passed BH `FDR < 0.05`—classic oral pathobionts like Gemella morbillorum and Fusobacterium nucleatum—while 0 unstratified pathways passed `FDR < 0.05`, reflecting functional redundancy."*

**Minute 2:45–3:45 | Leakage-Safe ML Comparison (Section 7)**
- Switch to **Section 7 (Model Performance Comparison)**.
- Say: *"Across 15 identical splits (`5 folds x 3 repeats`), Taxonomy Only reached `0.7095` ROC-AUC (`0.7388` PR-AUC) with HistGradientBoosting, Pathways Only reached `0.5831`, and naive concatenation dropped to `0.6731` (paired $p=0.0059$). Rather than manufacturing a result, this shows that coarse unstratified pathways add noise when rare species drive the phenotype."*

**Minute 3:45–5:00 | Explainability, Code Quality & Next Steps (Section 8 & `tests/`)**
- Switch to **Section 8 (Explainable AI)** and highlight `pytest` (`10/10` passing tests).
- Say: *"Held-out SHAP shows Taxonomy carries 60% of total attribution and 10/10 top permutation features. Next, I'd test late-fusion stacking, gene-family (KO) embeddings, and cross-cohort transfer across European/US CRC datasets."*

---

## Part II — Simulated Technical Mock Interview (TCS Research & Innovation Panel)

**Interviewer (Life Sciences Lead):** *Tell me why you didn't pick an IBD dataset, given gut dysbiosis is classic in IBD.*  
**Candidate:** *I audited all IBD cohorts in `curatedMetagenomicData` first. `VilaAV_2018` had 355 IBD samples and zero controls. `NielsenHB_2014` had 318 subjects, but all 82 IBD subjects were from Spain while 177 of 236 controls were from Denmark, confounding disease with geography, age (40.6 vs. 55.9), and BMI (23.8 vs. 29.3). `HMP_2019_ibdmdb` had 1,627 longitudinal samples from only 130 subjects, with just 27 healthy controls and higher baseline antibiotic use in IBD. `YachidaS_2019` gave me 504 independent single-country subjects with matched age and BMI.*

**Interviewer (AI/ML Lead):** *Your `Model B` (Pathways) only got 0.583 ROC-AUC and `Model C` actually lost to `Model A`. Isn't that a negative result? Did something go wrong in preprocessing?*  
**Candidate:** *I double-checked preprocessing carefully—including partitioning out 30,197 stratified rows and 589 `UNMAPPED`/`UNINTEGRATED` rows, and verifying separate CLR branches in `ColumnTransformer`. The result is scientifically consistent across three independent lines of evidence: pathway PERMANOVA was non-significant ($p=0.292$ vs. $p=0.001$ for taxonomy), zero pathways survived BH FDR vs. 24 species, and all three model families showed the exact same ordering (`A > C > B`). Biologically, low-abundance oral pathobionts drive CRC signal while housekeeping pathways exhibit functional redundancy across commensals; statistically, adding 409 low-SNR features triples dimensionality on 403 training samples per fold.*

**Interviewer (AI/ML Lead):** *Why did you build `PrevalenceFilter` and `CLRTransformer` as scikit-learn transformers instead of normalizing the CSV once in pandas?*  
**Candidate:** *Because filtering low-prevalence features or computing `0.5 * min(x > 0)` pseudocounts on the entire dataset leaks test-fold distributions into training folds. Wrapping them inside `Pipeline` + `ColumnTransformer` guarantees every fold estimates prevalence masks, pseudocounts, and scalers strictly on training subjects.*

**Interviewer (Life Sciences Lead):** *Your SHAP plot shows *Collinsella aerofaciens* and *Gemella morbillorum* as top features. Can we conclude they cause colorectal cancer?*  
**Candidate:** *No. `YachidaS_2019` is cross-sectional and observational, and `antibiotics_current_use` is missing in the curated metadata. SHAP measures predictive reliance within this dataset, not causal etiology—reverse causation from tumor microenvironment changes or altered transit time is very plausible. Establishing causality would require longitudinal pre-diagnostic cohorts or experimental validation.*

**Interviewer (Hiring Manager):** *How does your work on computational pathology (U-Net++/YOLOv8) and IMSc causal inference translate to Life Sciences R&D at TCS?*  
**Candidate:** *Whether working with gigapixel histopathology slides or shotgun metagenomic matrices, the core Research Engineer discipline is identical: domain-aware preprocessing, strict patient-level split hygiene, causal/confounder skepticism, explainable attributions, and reproducible software engineering with automated tests.*
