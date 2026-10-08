# Input specifications

This code-only repository does not distribute inputs or results. The specifications below are a template for documenting externally supplied files. Field names describe their meaning; map them to the exact columns expected by each released script before use.

## Required inputs

| Input | Minimum information | Used for |
| --- | --- | --- |
| Birth weight variant table | Variant ID, chromosome, position/build, effect/other alleles, fetal and maternal beta, SE and P value | Variant selection, classification and effect orientation |
| Trait GWAS manifest | Trait name, local file path, source/accession, ancestry, genome build, sample-size definition and fallback N where needed | Locating and interpreting GWAS files |
| Trait GWAS summary statistics | Variant ID or mapped coordinates, effect/other alleles, beta and SE or supported P-value-based Z-score inputs, N where available | Allele alignment and clustering matrix construction |
| Cluster score weights | Variant ID, cluster, scoring allele, other allele and numeric weight; associated genome build | Downstream score calculation; generated locally or supplied externally |
| Cohort inputs | Participant linkage key, allele-labelled genotype dosages, outcomes, measurement ages and model covariates | Analyses run with authorized cohort data |
| Cohort result summaries | Cohort, trait, cluster, model/subgroup, estimate, SE, P value and sample size; age/time point and confidence intervals where applicable | Processing locally generated or collaborator-returned results |

## Conventions

- **Variants:** record the genome build and ID format. The inspected clustering workflow uses GRCh37 coordinates and aligns trait effects to the fetal birth weight-increasing allele.
- **Effects:** document outcome units, transformations, allele direction and estimate scale, including beta versus log odds ratio. Specify whether scores and outcomes were standardized and within which population/subgroup.
- **Sample size:** distinguish total N, effective N and per-variant N. Identify fallback values explicitly.
- **Missing values:** define source-specific missing-value codes and their conversion to R `NA`. Zero is not a general missing-value code.
- **Models:** record covariates, exclusions, age definitions, sex stratification and sensitivity-analysis identifiers. Follow the relevant cohort protocol.
- **Results:** retain full numeric precision locally; check duplicates, positive SEs, valid P values, and consistent cluster/trait labels before integration.

## Access and provenance

For each input, complete: **source or cohort; accession/version/date; access URL or procedure; column mapping; units/build; analysis stage**. For collaborator summaries, also record the analysis-plan version and any reported deviations.

Keep data paths and credentials in local configuration. Participant inputs, returned summaries, derived tables and figures remain outside the public repository. See [analysis_workflow.md](analysis_workflow.md) for the stage order.
