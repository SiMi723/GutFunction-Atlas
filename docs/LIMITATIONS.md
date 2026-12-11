# Limitations and Constraints

GutFunction Atlas is an exploratory computational biology prototype. The following methodological, biological, and dataset constraints prevent clinical interpretation or causal claims:

1. **Cross-Sectional Observational Study Design:**
   `YachidaS_2019` profiles stool metagenomes at a single timepoint per participant. Observed taxonomic or pathway shifts may reflect downstream consequences of colorectal carcinogenesis (e.g., mucosal inflammation, altered bowel transit, occult bleeding, dietary changes, or clinical workup) rather than causal etiology.

2. **Unmeasured Medication and Antibiotic Exposure:**
   In `curatedMetagenomicData` (`v3.22.0`), `antibiotics_current_use` is `NA` across `100%` of `YachidaS_2019` records. Proton pump inhibitors, metformin, laxatives, bowel preparation history, and dietary intake are also absent from the curated metadata table, leaving residual confounding possible.

3. **Genetic Potential vs. In-Vivo Activity:**
   HUMAnN3 `pathway_abundance` quantifies metagenomic DNA gene-family coverage across MetaCyc reactions—not mRNA transcription (metatranscriptomics), protein expression (metaproteomics), or actual metabolite concentrations (metabolomics).

4. **High Unmapped / Unintegrated Fraction & Compositional Closure:**
   In the raw `YachidaS_2019` pathway table (`31,291` columns), technical categories (`UNMAPPED`, `UNINTEGRATED`, and stratified `UNINTEGRATED|<taxon>`) account for `95.9%` of total matrix mass, while unstratified MetaCyc community pathways (`505` columns) represent `2.64%` (`sample sum range: 0.0230–0.0748`). Compositional CLR normalization mitigates sample-sum shifts using training-fold pseudocounts (`0.5 * min(x > 0)`), which introduces sensitivity to zero-inflation in sparse features.

5. **Exclusion of Stratified Pathway Contributions in Primary Vectors:**
   `30,197` taxon-stratified pathway features were excluded from Model B/C inputs to avoid double-counting unstratified totals and extreme collinearity ($p \gg n$). While methodologically sound, this discards taxon-specific metabolic attribution within pathways.

6. **Single-Country Cohort Generalizability:**
   All `504` analyzed participants (`258` CRC, `246` healthy) are from Japan (`JPN`). Microbiome composition varies substantially across geography, ethnicity, and diet; external cross-cohort validation (e.g., European or North American CRC cohorts) is required before generalizing predictive performance.

7. **No Clinical Validation:**
   No prospective validation, calibration against clinical screening benchmarks (such as FIT/FOBT or colonoscopy), or regulatory evaluation has been performed. Model outputs must not be used for patient diagnosis or clinical decision-making.
