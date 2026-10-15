# Input specifications

This code-only repository does not distribute inputs or results. The specifications document externally supplied files.

## Required inputs

| Input | Minimum information | Used for |
| --- | --- | --- |
| Birth weight variant table | Variant ID, chromosome, position/build, effect/other alleles, fetal and maternal beta, SE and P value, weighted linear model-adjusted fetal and maternal beta and SE | `01_GWAS_preprocessing.ipynb`: Variant selection, classification and effect orientation |
| Trait GWAS metadata | Trait name, local file path, source/accession, sample-size | `01_GWAS_preprocessing.ipynb`: Locating GWAS files |
| Trait GWAS summary statistics | Variant ID or mapped coordinates, effect/other alleles, beta and SE or supported P-value-based Z-score inputs, N where available | `01_GWAS_preprocessing.ipynb`: Allele alignment and clustering matrix construction |
| Cluster score weights | Variant ID, cluster, BW increasing allele, other allele and cluster weight | `04_pPS_construction.ipynb`: Downstream score calculation |
| Cohort inputs | Participant linkage key, allele-labelled genotype dosages, ancestral principal components (PC) outcomes, model covariates | Downstream analyses run with authorized cohort data |
| Cohort result summaries | Cohort, trait, age/timepoint, cluster, model/subgroup, estimate, SE, P value and sample size | Locally generated or collaborator-returned results |

