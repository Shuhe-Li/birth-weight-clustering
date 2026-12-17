# Genetic clustering of birth weight-associated loci

Analysis code accompanying **Genetic clustering links birth weight-associated loci to distinct childhood growth patterns and later-life cardiometabolic diseases**.

The project aims at identifying clusters of birth weight-associated genetic variants using genome-wide association study (GWAS) summary statistics 
of adult anthropometric or metabolic traits, and examining associations of cluster partitioned polygenic scores (pPS) with childhood growth 
and cardiometabolic outcomes in European and East Asian ancestries.



## Overview

This is a **code-only repository**. Input datasets, cohort summary results, result tables, and generated figures are not distributed. The notebooks contain code and explanatory text with saved outputs cleared.

The workflow covers:

1. Variant selection, allele harmonisation, and preparation of trait association matrices.
2. Bayesian non-negative matrix factorisation (bNMF) and cluster membership selection. K-means analysis is also included as a validation.
3. Downstream analyses between cluster pPS and anthropometric measurements in birth cohorts and other outcomes.
4. Sex-stratified cohort models, SHBG follow-up and code for generating manuscript figures.



## Repository organisation

The repository contains:

| Directory | Purpose |
| --- | --- |
| scripts/ | Reusable functions for preprocessing, clustering, score analysis, and plotting |
| notebooks/ | Annotated analyses combining scientific explanations, parameter choices, and calls to functions in `scripts/` |
| docs/ | Input specifications, detailed analysis workflow |




## Cohort analyses

Our team performed downstream analyses in three birth cohorts: the Exeter Family Study of Childhood Health (EFSOCH) study, the UK Millennium Cohort Study (MCS), and the Japan Environment and Children's Study (JECS). Investigators in two additional cohorts, i.e. the Norwegian Mother, Father and Child Cohort Study (MoBa) and the Born in Guangzhou Cohort Study (BIGCS), performed analyses following supplied analysis plans and returned summary results.

The repository includes individual-level analyses for EFSOCH and MCS and a summary-statistics analysis for JECS. Collaborator-executed cohort code is not included.



## Requirements and use

The notebooks use **R through a Jupyter R kernel**. Scoring in EFSOCH and MCS requires `index_bgen` and `perl` on the PATH and an externally supplied `generate_GRS.pl`.

Several GWAS extraction steps call **Unix command-line** tools, including `head`, `tail`, `grep`, `gzip`, and `unzip` in the preparation code. Variant pruning and the SHBG LD lookup require network access and an LDlink API token set in `LDLINK_TOKEN`.

Across the preprocessing, bNMF and K-means notebooks, the R packages include `tidyverse`, `readxl`, `data.table`, `stringr`, `LDlinkR`, `pheatmap`, `RColorBrewer`, and `NbClust`. Downstream notebooks use additional packages, including `meta`, `metafor`, and cohort-specific data readers.

Cohort analyses require authorised access to the corresponding inputs. Data availability and access restrictions should be read alongside the manuscript's Data Availability statement.



## Code provenance

The clustering workflow was adapted from
[gwas-partitioning/bnmf-clustering](https://github.com/gwas-partitioning/bnmf-clustering).
We acknowledge its developers. Study-specific work applies the pipeline to birth weight variants and associated traits.

Relevant methodological references include:

- [Udler et al. (2018), *Type 2 diabetes genetic loci informed by multi-trait associations point to disease mechanisms and subtypes: A soft clustering analysis.*](https://doi.org/10.1371/journal.pmed.1002654)
- [Kim et al. (2023), *High-throughput genetic clustering of type 2 diabetes loci reveals heterogeneous mechanistic pathways of metabolic disease.*](https://doi.org/10.1007/s00125-022-05848-6)



## Citation and contact

**Manuscript:** [Li, S., Fragoso-Bargas, N., Feng, J., Naveen, B. G., Jaitner, A., Vaudel, M., Ruth, K. S., Beaumont, R. N., He, J.-R., Johansson, S., Qiu, X., & Freathy, R. M. (2026). Genetic clustering links birth weight-associated loci to distinct childhood growth patterns and later-life cardiometabolic diseases.](https://doi.org/10.64898/2026.12.07.26369818)


**Contact:** Shuhe Li, Graduate Research Assistant, University of Exeter (S.Li7@exeter.ac.uk)


