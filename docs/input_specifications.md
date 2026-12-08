# Input specifications

This code-only repository does not distribute inputs or results. The specifications document externally supplied files.

## Required inputs

| Input | Minimum information | Used for |
| --- | --- | --- |
| Birth weight variant table | GRCh37 chromosome and position, rsID, both alleles, fetal beta, fetal and maternal P values, and WLM-adjusted fetal and maternal betas and SEs. Notebook 02 also uses the gene label. | Variant selection, effect orientation and cluster annotation (01–02) |
| Trait GWAS metadata | `Trait`, `File_path` and `Sample_size` in the `main` sheet of `Traits/Traits.xlsx` | Locate trait GWAS and supply fallback sample sizes (01) |
| Trait GWAS summary statistics | rsID, both alleles, signed beta, P value and sample size from the file or metadata. Supply SE when available. If the trait has no SE values for matched variants, the code derives signed Z-scores from beta and P. | Allele alignment, trait selection and matrix construction (01) |
| Individual-level scoring inputs | GRCh37 BGEN files with matching `.sample` and `.bgen.index` files for chromosomes 1–22, plus a `<cluster>_snp.txt` and `<cluster>_weight.txt` pair for each cluster. Each headerless weight file lists the variant ID, birth-weight-increasing allele, other allele and weight. | EFSOCH and MCS score calculation (04–05) |
| Cohort phenotypes and covariates | Participant linkage key, outcomes, sex, ages and ancestry PCs. EFSOCH also uses batch and exclusion flags. MCS uses ethnicity and a twin/duplicate ID list. | EFSOCH and MCS regressions (04–05) |
| Downstream GWAS and cluster files | JECS uses rsID-based cluster files and GWAS (06). Cardiometabolic and puberty analyses use four-column, headerless cluster weight files matched to GWAS by GRCh37 coordinates (07–08). Each GWAS needs both alleles, beta and SE or a usable two-sided P value. | Inverse-variance pooling of variant effects by outcome and cluster |
| SHBG follow-up inputs | Lower-SHBG cluster file with `rsID`, `Fetal_BW_Inc_Allele` and `Ref_Allele`, plus the Ruth et al. sex hormone GWAS files with signed effects and SEs | Variant lookup, pooling and LD analysis (09) |

Prepare the downstream cluster files from the selected variants in notebook 02 using the filenames and layouts expected by each downstream notebook.
