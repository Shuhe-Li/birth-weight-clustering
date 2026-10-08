# Genetic clustering of birth weight-associated loci

Analysis code accompanying **Genetic clustering links birth weight-associated loci to distinct childhood growth patterns and later-life cardiometabolic diseases**.

The project aims at identifying clusters of birth weight-associated genetic variants using genome-wide association study (GWAS) summary statistics 
of adult anthropometric or metabolic traits, and examining associations of cluster partitioned polygenic scores (pPS) with childhood growth 
and cardiometabolic outcomes in European and East Asian ancestries.



## Overview

This is a **code-only repository**. Input datasets, cohort summary results, result tables, and generated figures are not distributed. Released notebooks will contain code and explanatory text with saved outputs cleared.

The workflow covers:

1. Variant selection, allele harmonisation, and preparation of trait association matrices.
2. Bayesian non-negative matrix factorisation (bNMF) and cluster membership selection. K-means analysis is also included as a validation.
3. Downstream analyses between cluster pPS and anthropometric measurements in birth cohorts and other outcomes.
4. Sensitivity analyses and code for generating manuscript tables and figures.



## Repository organisation

The repository contains:

| Directory | Purpose |
| --- | --- |
| scripts/ | Reusable functions for preprocessing, clustering, score analysis, and plotting |
| notebooks/ | Annotated analyses combining scientific explanations, parameter choices, and calls to functions/ |
| docs/ | Input specifications, detailed analysis workflow, and cohort analysis plans |




## Cohort analyses

Our team performed downstream analyses in three birth cohorts: the Exeter Family Study of Childhood Health (EFSOCH) study, the UK Millennium Cohort Study (MCS), and the Japan Environment and Children's Study (JECS). Investigators in two additional cohorts, i.e. the Norwegian Mother, Father and Child Cohort Study (MoBa) and the Born in Guangzhou Cohort Study (BIGCS), performed analyses following supplied analysis plans and returned summary results.

The release will include the executed code for the three locally analysed cohorts, the plans supplied to the other two cohorts, and our code for processing and integrating returned results. Collaborator-executed cohort code is not included. 



## Requirements and use

The notebooks use **R through a Jupyter R kernel**. The score-generation utility uses **Perl**.

Several GWAS extraction steps call **Unix command-line** tools, including `head`, `tail`, `grep`, `gzip`, `unzip`, and `awk` in the preparation code. **LDlink** pruning also requires network access and a user-supplied API token. 

Packages directly used by the main clustering notebook include `tidyverse`, `readxl`, `data.table`, `stringr`, `LDlinkR`, `NMF`, `xlsx`, `pheatmap`, `RColorBrewer`, and `NbClust`. Downstream notebooks use additional packages, including `meta`, `metafor`, and cohort-specific data readers. 

Cohort analyses require authorised access to the corresponding inputs. Data availability and access restrictions should be read alongside the manuscript's Data Availability statement.



## Code provenance

The clustering workflow was adapted from
[gwas-partitioning/bnmf-clustering](https://github.com/gwas-partitioning/bnmf-clustering).
We acknowledge its developers. Study-specific work applies the pipeline to birth weight variants and associated traits.

Relevant methodological references include:

- [Udler et al. (2018), *Type 2 diabetes genetic loci informed by multi-trait associations point to disease mechanisms and subtypes: A soft clustering analysis.*](https://doi.org/10.1371/journal.pmed.1002654)
- [Kim et al. (2023), *High-throughput genetic clustering of type 2 diabetes loci reveals heterogeneous mechanistic pathways of metabolic disease.*](https://doi.org/10.1007/s00125-022-05848-6)



## Citation and contact

**Manuscript:** [Full citation and DOI/link]

**Contact:** Dr. Shuhe Li, Graduate Research Assistant, University of Exeter (S.Li7@exeter.ac.uk)


