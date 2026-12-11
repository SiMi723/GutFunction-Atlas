# Research Motivation

## 1. Biological Motivation: From "Who Is There?" to "What Are They Doing?"

Historically, clinical and observational microbiome studies focused heavily on **taxonomic composition**—measuring which bacterial taxa (genera, species, or strains) inhabit the human gut. However, human gut microbial communities exhibit substantial **inter-individual taxonomic variability** even among healthy adults, driven by diet, geography, host genetics, and stochastic colonization.

At the same time, unrelated microbial taxa often encode overlapping biochemical capabilities—a phenomenon known as **functional redundancy**. Consequently, two individuals with divergent species-level profiles may maintain similar core metabolic functions (such as short-chain fatty acid [SCFA] biosynthesis, bile acid transformation, or amino acid synthesis), whereas subtle shifts in community functional capacity may signal early **gut dysbiosis** before or alongside taxonomic turnover.

## 2. Inspiration from TCS Research

This project is an **independent research implementation** inspired by the publicly documented research direction outlined in Tata Consultancy Services (TCS) Research's white paper:

> **Leveraging Microbial Functions to Monitor and Improve Gut Health** (TCS Research; authored by Chandrani Bose, Swadha Anand, with leadership inputs from Dr. Rajgopal Srinivasan and Dr. Sharmila Mande).
> URL: <https://www.tcs.com/what-we-do/research/white-paper/improving-gut-health-using-microbial-functions>

Key conceptual pillars from that public white paper include:
1. **Functional Profiling Over Pure Taxonomy:** Moving beyond "who is there" to characterize the metabolic and biochemical functions encoded by gut microbes.
2. **Non-Invasive Stool Metagenomic Assessment:** Using shotgun stool metagenomics to quantify microbial signatures of gut dysbiosis.
3. **Pathway-Level Biomarkers & Systems Thinking:** Summarizing complex microbial communities into interpretable pathway-level and functional markers.

### Explicit Scope and Independence Disclaimer

- **Independent Prototype:** GutFunction Atlas is an independent, open-source educational and research-engineering implementation.
- **No Proprietary Assets:** It does **not** reproduce TCS proprietary knowledge bases, scoring algorithms, or clinical datasets, nor does it claim affiliation with or endorsement by TCS.
- **Narrower Empirical Question:** Rather than building a proprietary wellness score or clinical intervention engine, GutFunction Atlas isolates and rigorously tests a foundational scientific question on public Bioconductor data.

## 3. Central Research Question

> **Can microbial functional pathway profiles provide complementary or improved predictive information over taxonomic abundance profiles when distinguishing gut-health phenotypes?**

To test this empirically without confirmation bias, GutFunction Atlas evaluates three representations on the **exact same eligible subjects**, using identical subject-aware cross-validation splits:
1. **Model A (Taxonomic only):** Species-level relative abundance profiles (MetaPhlAn3).
2. **Model B (Functional pathways only):** Unstratified metabolic pathway abundance profiles (HUMAnN3 / MetaCyc).
3. **Model C (Combined):** Joint taxonomic and functional pathway profiles.

We treat whether functional profiles outperform or complement taxonomy as an **empirical question**, explicitly auditing predictive performance, statistical associations, feature redundancy, explainability, and limitations preventing clinical translation.
