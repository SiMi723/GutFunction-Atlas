# Literature Review & Scientific References

## 1. Functional vs. Taxonomic Profiling in Gut Microbiome Research

Human gut metagenomics initially centered on taxonomic profiling (16S rRNA amplicon sequencing or shotgun marker-gene profiling), revealing associations between community composition and host phenotypes such as inflammatory bowel disease (IBD), colorectal cancer (CRC), type 2 diabetes, and cardiometabolic disorders. However, large cohort studies—including the Human Microbiome Project and population cohorts—demonstrated wide inter-individual taxonomic variation among healthy adults alongside strong conservation of core metabolic pathways, reflecting **functional redundancy** across phylogenetically distinct taxa.

This biological principle motivates functional metagenomic profiling: evaluating microbial gene families and MetaCyc metabolic pathways alongside species composition.

### Relationship to TCS Research Inspiration

Tata Consultancy Services (TCS) Research's white paper, *"Leveraging Microbial Functions to Monitor and Improve Gut Health"* (Bose, Anand, Srinivasan, & Mande; [TCS White Paper](https://www.tcs.com/what-we-do/research/white-paper/improving-gut-health-using-microbial-functions)), outlines an *in silico* functional microbiome framework that contrasts commensal and pathogenic microbial functions, tracks dysbiosis non-invasively from stool sequencing data, and summarizes functional balance into gut-health assessments.

**GutFunction Atlas** is an independent, narrower open-source study inspired by that public functional-profiling paradigm. Rather than reproducing proprietary TCS knowledge bases or scoring engines, it rigorously tests whether HUMAnN3 pathway profiles add complementary or improved predictive value beyond MetaPhlAn3 species profiles on public Bioconductor data.

## 2. Primary Dataset & Bioinformatic Tools

- **curatedMetagenomicData:** Pasolli, E., Schiffer, L., Manghi, P., Renson, A., Obenchain, V., Truong, D. T., Beghini, F., Malik, F., Ramos, M., Dowd, J. B., Huttenhower, C., Morgan, M., Segata, N., & Waldron, L. (2017). Accessible, curated metagenomic data through ExperimentHub. *Nature Methods*, 14(11), 1023–1024. DOI: [10.1038/nmeth.4468](https://doi.org/10.1038/nmeth.4468)
- **bioBakery 3 (MetaPhlAn 3 & HUMAnN 3):** Beghini, F., McIver, L. J., Blanco-Míguez, A., Dubois, L., Asnicar, F., Maharjan, S., Mailyan, A., Manghi, P., Scholz, M., Thomas, A. M., Valles-Colomer, M., Weingart, G., Zhang, Y., Zolfo, M., Huttenhower, C., Franzosa, E. A., & Segata, N. (2021). Integrating taxonomic, functional, and strain-level profiling of diverse microbial communities with bioBakery 3. *eLife*, 10, e65088. DOI: [10.7554/eLife.65088](https://doi.org/10.7554/eLife.65088)
- **Primary Selected Cohort (`YachidaS_2019`):** Yachida, S., Mizutani, S., Shiroma, H., Shiba, S., Nakajima, T., Sakamoto, T., Watanabe, H., Masuda, K., Nishimoto, Y., Kubo, M., Hosoda, F., Rokutan, H., Matsumoto, M., Takamaru, H., Yamada, M., Matsuda, T., Iwasaki, M., Yamaji, T., Yachida, T., Soga, T., Kurokawa, K., Toyoda, A., Ogura, Y., Hayashi, T., Hatakeyama, M., Nakagama, H., Saito, Y., Fukuda, S., Shibata, T., & Yamada, T. (2019). Metagenomic and metabolomic analyses reveal distinct stage-specific phenotypes of the gut microbiota in colorectal cancer. *Nature Medicine*, 25(6), 968–976. DOI: [10.1038/s41591-019-0458-7](https://doi.org/10.1038/s41591-019-0458-7)

## 3. Statistical & Compositional Foundations

- **Compositional Data Analysis (CLR):** Aitchison, J. (1982). The Statistical Analysis of Compositional Data. *Journal of the Royal Statistical Society: Series B (Methodological)*, 44(2), 139–160. DOI: [10.1111/j.2517-6161.1982.tb01195.x](https://doi.org/10.1111/j.2517-6161.1982.tb01195.x)
- **False Discovery Rate Control:** Benjamini, Y., & Hochberg, Y. (1995). Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *Journal of the Royal Statistical Society: Series B (Methodological)*, 57(1), 289–300. DOI: [10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
- **PERMANOVA:** Anderson, M. J. (2001). A new method for non-parametric multivariate analysis of variance. *Austral Ecology*, 26(1), 32–46. DOI: [10.1046/j.1442-9993.2001.01070.x](https://doi.org/10.1046/j.1442-9993.2001.01070.x)
- **TCS Research White Paper (Inspiration):** Tata Consultancy Services (TCS) Research. *Leveraging Microbial Functions to Monitor and Improve Gut Health*. <https://www.tcs.com/what-we-do/research/white-paper/improving-gut-health-using-microbial-functions>
