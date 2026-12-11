# Scientific & Computational Learning Guide — GutFunction Atlas

This guide explains every biological concept (Section 14B) and computational method (Section 14C) used in **GutFunction Atlas**, structured so you can explain them clearly from first principles in your TCS Research & Innovation interview.

---

## Part I — Biological & Microbiome Fundamentals

### 1. Gut Microbiome vs. Microbiota
- **Gut Microbiota:** The collection of living microorganisms (bacteria, archaea, fungi, protists, and viruses) inhabiting the gastrointestinal tract.
- **Gut Microbiome:** The broader ecological system comprising the microbiota **plus** their collective genomes ("theater of activity": structural elements, microbial genes, metabolites, and surrounding intestinal environment).
- *Interview distinction:* Profiling *who* is present (16S rRNA or species counts) studies microbiota composition; profiling collective genes and metabolic pathways studies microbiome function.

### 2. Metagenomics & Shotgun Sequencing
- **16S rRNA amplicon sequencing:** Amplifies a single conserved bacterial marker gene (16S rRNA). Cheap, but limited to genus/broad taxonomic resolution and gives *no* direct measurement of metabolic genes (tools like PICRUSt2 only *infer* function).
- **Whole-genome shotgun metagenomics:** Randomly fragments and sequences **all** extracted microbial (and trace host) DNA in a stool sample. Enables species/strain-level taxonomy **and** direct quantification of microbial gene families and metabolic pathways—at higher sequencing cost and bioinformatic complexity.

### 3. Taxonomic vs. Functional Profiling
- **Taxonomic profiling ("Who is there?"):** Estimates relative abundances of microbial clades (phylum down to species/strain) from metagenomic reads.
- **Functional profiling ("What can they do?"):** Quantifies abundances of gene families (e.g., UniRef90, KEGG Orthologs) and reconstructed biochemical pathways (e.g., MetaCyc pathways).
- **Critical caveat:** DNA-based shotgun functional abundance measures **genetic functional potential** (gene copy abundance), **not** actual mRNA transcription (metatranscriptomics) or *in-vivo* metabolite concentrations (metabolomics).

### 4. Microbial Diversity (Alpha & Beta)
- **Alpha diversity (within-sample):**
  - *Richness:* Number of distinct species or pathways detected above zero.
  - *Shannon index ($H = -\sum p_i \ln p_i$):* Combines richness and evenness; sensitive to rare taxa.
  - *Simpson index ($1 - \sum p_i^2$):* Probability two randomly sampled reads belong to different taxa; weighted toward dominant taxa.
  - *Pielou's evenness ($J = H / \ln S$):* Uniformity of abundances across observed features.
- **Beta diversity (between-sample dissimilarity):**
  - *Bray–Curtis dissimilarity:* Non-Euclidean compositional dissimilarity based on absolute abundance differences.
  - *Aitchison distance:* Euclidean distance computed on **CLR-transformed** profiles—mathematically coherent on the compositional simplex.
  - *PCoA & PERMANOVA:* PCoA projects pairwise sample distances into orthogonal principal coordinates; PERMANOVA tests whether group centroids differ more than expected under label permutation.

### 5. Dysbiosis
- **Dysbiosis:** A persistent perturbation of microbial community structure and/or functional capacity relative to a healthy reference state, often characterized by loss of beneficial commensals (e.g., butyrate-producing *Roseburia*, *Faecalibacterium*) and expansion of opportunistic or oral-origin pathobionts (e.g., *Fusobacterium nucleatum*, *Parvimonas micra*, *Gemella morbillorum* in CRC).
- Importantly, dysbiosis is context-dependent—there is no single universal "healthy microbiome" composition across geographies and diets.

### 6. Metabolic Pathways & Short-Chain Fatty Acids (SCFAs)
- **Metabolic pathways (MetaCyc):** Curated chains of enzymatic reactions converting substrates into biomass precursors or secreted metabolites.
- **Short-chain fatty acids (SCFAs):** Acetate, propionate, and **butyrate**, produced primarily by anaerobic bacterial fermentation of dietary fiber and resistant starch (and secondary amino acid fermentation pathways such as L-lysine fermentation to acetate/butanoate).
- **Why SCFAs matter in gut health:** Butyrate is the primary energy source for colonocytes, strengthens epithelial tight junctions, modulates Treg immune tolerance via HDAC inhibition and GPCR signaling, and suppresses mucosal inflammation.

### 7. Functional Redundancy
- **Functional redundancy:** Multiple phylogenetically unrelated bacterial species encode the same core metabolic pathways (e.g., glycolysis, amino acid synthesis, nucleotide salvage, central carbon metabolism).
- **Consequence for modeling:** Because different healthy individuals harbor different species that perform similar biochemical functions, community-wide pathway profiles tend to exhibit lower inter-subject variance and higher prevalence (~95–100% for core pathways) than individual species—meaning unstratified pathways can miss rare species-specific virulence or pathobiont signals while capturing broader metabolic shifts.

---

## Part II — Computational & Statistical Methods

### 8. MetaPhlAn3 & HUMAnN3 (bioBakery 3)
- **MetaPhlAn3:** Maps shotgun reads against a curated database of clade-specific marker genes (~1.1M markers) rather than whole genomes, yielding fast, accurate species-level **relative abundances** (summing to ~100%).
- **HUMAnN3:** Stratified tiered alignment:
  1. Maps reads against pangenomes of species identified by MetaPhlAn3 (ChocoPhlAn).
  2. Aligns remaining unmapped reads via translated search (DIAMOND) against UniRef90 protein databases.
  3. Aggregates gene families into **MetaCyc pathway abundances** (normalized gene-family coverage across pathway reactions) and **pathway coverage** (completeness).
- **Stratified vs. Unstratified vs. Technical outputs:**
  - *Unstratified:* Total community abundance of pathway $P$.
  - *Stratified (`P|g__Genus.s__Species`):* Fraction of pathway $P$ contributed by a specific taxon. Never mix stratified and unstratified rows as independent features.
  - *Technical (`UNMAPPED`, `UNINTEGRATED`):* Reads not matching reference proteins or not assigned to MetaCyc pathways (~95.9% of raw matrix mass in `YachidaS_2019`).

### 9. Compositional Data & CLR Transformation
- Sequencing yields *relative* proportions constrained to an arbitrary library sum (a simplex), not absolute cell counts. If one taxon doubles in relative abundance, others *must* mathematically decrease even if their true biological load did not change (negative correlation bias).
- **Centered Log-Ratio (CLR):** $\text{CLR}(x_i) = \log(x_i + \epsilon) - \frac{1}{D}\sum_{j=1}^D \log(x_j + \epsilon)$. Maps simplex vectors into unconstrained Euclidean space using log-ratios relative to the sample's geometric mean.
- **Zero handling:** Because $\log(0)$ is undefined, a small pseudocount $\epsilon$ (here `0.5 * min(x > 0)` estimated strictly within the training fold) is added before taking logs.
- **Modality separation:** Taxonomic proportions and pathway abundances live on separate simplices, so `GutFunction Atlas` computes taxonomic CLR and pathway CLR in **independent `ColumnTransformer` branches**.

### 10. Non-Parametric Testing, Effect Sizes & BH FDR
- **Mann–Whitney $U$ test:** Rank-based test comparing two independent groups without assuming normality—ideal for zero-inflated, skewed microbiome abundances.
- **Cliff's $\delta$:** Non-parametric effect size $\delta = P(X_{\text{case}} > X_{\text{ctrl}}) - P(X_{\text{case}} < X_{\text{ctrl}}) \in [-1, 1]$, invariant to monotonic transformations and directly interpretable ($|\delta| < 0.147$ negligible, $< 0.33$ small, $< 0.474$ medium, $\ge 0.474$ large).
- **Benjamini–Hochberg (BH) FDR:** When testing hundreds of species or pathways simultaneously, controlling Family-Wise Error Rate (Bonferroni) sacrifices power; BH controls the expected proportion of false discoveries ($q$-value $< 0.05$).

### 11. Machine Learning Models & Evaluation Metrics
- **L2-Regularized Logistic Regression:** Linear model in CLR space; coefficients directly reflect log-odds contributions of log-ratio features, ideal for high-dimensional ($p \approx 200\text{–}600$) biological data.
- **Random Forest & HistGradientBoosting:** Non-linear tree ensembles capturing threshold effects, zero-inflation splits, and feature interactions without parametric assumptions.
- **ROC-AUC vs. PR-AUC:**
  - *ROC-AUC:* Probability that a randomly chosen positive ranks above a randomly chosen negative; insensitive to class prevalence, which can look misleadingly high under severe class imbalance when true negatives are abundant.
  - *PR-AUC:* Area under the Precision-Recall curve; baseline equals positive prevalence ($0.512$ here, or e.g. $0.10$ in screening). Directly measures how cleanly positive predictions avoid false alarms.

### 12. Data Leakage Prevention
- **Subject-level grouping:** Repeated samples from the same subject must never appear in both train and test folds (`StratifiedGroupKFold`).
- **In-fold preprocessing:** Prevalence filtering, pseudocount estimation ($\epsilon$), CLR geometric means, standardization (`StandardScaler`), and hyperparameter tuning (`GridSearchCV`) run strictly inside each training fold.

### 13. Explainable AI (XAI)
- **Permutation Importance (on held-out folds):** Measures drop in test ROC-AUC when one feature is randomly shuffled across validation samples—capturing actual out-of-sample predictive reliance rather than training-set impurity bias.
- **SHAP (SHapley Additive exPlanations):** Game-theoretic attribution decomposing each prediction into additive feature contributions relative to a baseline expectation (`LinearExplainer` for logistic regression, `TreeExplainer` for tree ensembles).
- **Crucial caveat:** High SHAP or permutation importance means the model uses that feature for prediction—it does **not** prove statistical significance on its own or causal biological pathogenesis.
