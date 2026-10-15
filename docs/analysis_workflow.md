# Analysis workflow

## Before running

Obtain the required inputs (e.g. variant table, trait GWAS) and cohort permissions described in [input_specifications.md](input_specifications.md). Configure local paths, credentials and output directories.

## Workflow order

| Stage | Action | Current code  |
| --- | --- | --- |
| 1. Select variants and traits | Filter and finalise the BW variant and associated trait sets | [`01_GWAS_preprocessing.ipynb`](../notebooks/01_GWAS_preprocessing.ipynb) |
| 2. Prepare matrix | Align variant with trait GWAS associations and generate non-negative Z-score matrix | [`01_GWAS_preprocessing.ipynb`](../notebooks/01_GWAS_preprocessing.ipynb) |
| 3. Run bNMF | Fit the non-negative Z-score matrix with bNMF and define cluster membership | [`02_bNMF_clustering.ipynb`](../notebooks/02_bNMF_clustering.ipynb) |
| 4. Validate with K-means | Fit the original Z-score matrix with K-means clustering and compare cluster profiles | [`03_Kmeans_clustering.ipynb`](../notebooks/03_Kmeans_clustering.ipynb) |
| 5. Calculate cluster partitioned polygenic scores | Calculate individual-level cluster pPS | [`04_pPS_construction.ipynb`](../notebooks/04_pPS_construction.ipynb) |
| 6. Run local individual-level cohort analyses | Extract phenotypes, apply cohort exclusions, and fit the specified models | [`05_EFSOCH_analyses.ipynb`](../notebooks/05_EFSOCH_analyses.ipynb), [`06_MCS_analyses.ipynb`](../notebooks/06_MCS_analyses.ipynb) |
| 7. Meta analyses | Extract estimates of top-weighted variants and meta-analyse using GWAS summary statistics | [`07_JECS_analyses.ipynb`](../notebooks/07_JECS_analyses.ipynb), [`08_cardiometabolic.ipynb`](../notebooks/08_cardiometabolic.ipynb), [`09_puberty_growth.ipynb`](../notebooks/09_puberty_growth.ipynb) |
| 8. Post-hoc analyses | Generate sex hormone-related polygenic scores and conduct linear regression analyses in individual-level cohorts | [`10_SHBG_followup.ipynb`](../notebooks/10_SHBG_followup.ipynb) |
| 9. Generate manuscript outputs | Produce tables and figures from the finalized summaries | Relevant plotting notebooks; add the final figure/table-to-code mapping |


## Downstream cohort-specific analyses
| Cohort | Ancestry | Outcome | Covariates | Model/subgroup |
| --- | --- | --- | --- | --- |
| EFSOCH | EUR | (i) Birth traits include birth weight, birth length, birth head circumference, ponderal index, sum of skinfold thickness, chest circumference, waist circumference, placental weight. (ii) Postnatal anthropometric traits include body weight, height and BMI at 12 weeks, age 1 and 2 years.	| Fetal sex, age, first 5 PCs, batch information | (i) Main regression on weighted cluster pPS; (ii) Sensitivity analysis on unweighted pPS; (iii) Sex-specific analysis; (iv) Conditional fetal and maternal association analysis; (v) Follow-up analysis using sex hormone-related variants  |
| MCS | EUR | Anthropometric traits include birth weight, body weight, height and BMI at age 3, 5, 7, 11 and 14 years. | Fetal sex, age, first 5 PCs | (i) Main regression on weighted cluster pPS; (ii) Sensitivity analysis on unweighted pPS; (iii) Sex-specific analysis; (iv) Conditional fetal and maternal association analysis; (v) Follow-up analysis using sex hormone-related variants |
| MoBa | EUR | (i) Birth traits include birth weight, birth length and birth BMI. (ii) Postnatal anthropometric traits include body weight, height and BMI at age 6 weeks, 3, 6 and 8 months, 1 year, 16 months, 2, 3, 5, 7, 8 years. | Fetal sex, age, first 5 PCs, batch information | (i) Main regression on weighted cluster pPS; (ii) Sensitivity analysis on unweighted pPS; (iii) Sex-specific analysis; (iv) Conditional fetal and maternal association analysis; (v) Sensitivity analysis on different thresholds for cluster variant inclusion; (vi) Follow-up analysis using sex hormone-related variants |
| BIGCS | EAS | (i) Birth traits include birth weight and birth length. (ii) Postnatal anthropometric traits include body weight, height and BMI at age 6 weeks, 6 months, 1 year and 3 years.| Fetal sex, age, first 5 PCs | (i) Main regression on weighted cluster pPS; (ii) Sensitivity analysis on unweighted pPS; (iii) Sex-specific analysis |
| JECS | EAS | (i) Birth traits include birth weight, birth length, and birth BMI. (ii) Postnatal anthropometric traits include body height and BMI at age 1 and 6 months, 1 year (early and late), 1.5, 2, 2.5, 3, 3.5 and 4 years. | NA | Meta-analysis using summary-level pPS |
| EGG | Mixed | (i) The take-off phase of the pubertal growth spurt (height at age 10 in girls and 12 in boys), (ii) total pubertal growth (height gains between ages 8 and adult), (iii) late pubertal growth (height gains between ages 14 and adult), (iv) size, (v) timing, and (vi) intensity derived from the SITAR longitudinal models. | NA | Meta-analysis using summary-level pPS |
| CARDIoGRAMplusC4D | EUR |	Coronary artery disease	| NA | Meta-analysis using summary-level pPS |
| CKDGen | EUR | Chronic kidney disease	| NA | Meta-analysis using summary-level pPS |
| GIGASTROKE | EUR| Ischemic stroke	| NA | Meta-analysis using summary-level pPS |
| BBJ | EAS | Coronary artery disease | NA | Meta-analysis using summary-level pPS |
| BBJ | EAS | Chronic kidney disease | NA | Meta-analysis using summary-level pPS |
| GIGASTROKE | EAS | Ischemic stroke | NA | Meta-analysis using summary-level pPS |
