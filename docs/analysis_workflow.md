# Analysis workflow

## Before running

Obtain the required inputs (e.g. variant table, trait GWAS) and cohort permissions described in [input_specifications.md](input_specifications.md). Configure local paths and the LDlink token. Create the LD-pruning output directory for notebook 01 and the results directories for notebooks 06–08 before running them.

## Workflow order

| Stage | Action | Current code  |
| --- | --- | --- |
| 1. Select variants and traits | Filter and finalise the BW variant and associated trait sets | [`01_GWAS_preprocessing.ipynb`](../notebooks/01_GWAS_preprocessing.ipynb) |
| 2. Prepare matrix | Align variant with trait GWAS associations and generate non-negative Z-score matrix | [`01_GWAS_preprocessing.ipynb`](../notebooks/01_GWAS_preprocessing.ipynb) |
| 3. Run bNMF | Fit the non-negative Z-score matrix with bNMF and define cluster membership | [`02_bNMF_clustering.ipynb`](../notebooks/02_bNMF_clustering.ipynb) |
| 4. Validate with K-means | Fit K-means to the imputed, correlation-filtered and sample-size-adjusted signed Z-score matrix | [`03_Kmeans_clustering.ipynb`](../notebooks/03_Kmeans_clustering.ipynb) |
| 5. Calculate pPS and fit individual-level models | Calculate weighted cluster scores, apply cohort exclusions and fit pooled and sex-stratified regressions | [`04_EFSOCH_analyses.ipynb`](../notebooks/04_EFSOCH_analyses.ipynb), [`05_MCS_analyses.ipynb`](../notebooks/05_MCS_analyses.ipynb) |
| 6. Analyse GWAS summary statistics | Align variant effects to the birth-weight-increasing allele and pool them by inverse variance within each outcome and cluster | [`06_JECS_analyses.ipynb`](../notebooks/06_JECS_analyses.ipynb), [`07_cardiometabolic.ipynb`](../notebooks/07_cardiometabolic.ipynb), [`08_puberty_growth.ipynb`](../notebooks/08_puberty_growth.ipynb) |
| 7. SHBG follow-up | Look up and pool the two lower-SHBG cluster variants in sex hormone GWAS, then examine LD with two cis-SHBG variants | [`09_SHBG_followup.ipynb`](../notebooks/09_SHBG_followup.ipynb) |


## Downstream cohort-specific analyses

The MoBa and BIGCS rows describe collaborator-run analyses. The other rows describe analyses in the released notebooks.

| Cohort | Ancestry | Outcome | Covariates | Model/subgroup |
| --- | --- | --- | --- | --- |
| EFSOCH | EUR | (i) Birth traits include birth weight, birth length, birth head circumference, ponderal index, sum of skinfold thickness, chest circumference, waist circumference, placental weight. (ii) Postnatal anthropometric traits include body weight, height and BMI at 12 weeks, age 1 and 2 years.	| Fetal sex, age, first 5 PCs, batch information | Pooled and sex-stratified regressions on weighted cluster pPS  |
| MCS | EUR | Anthropometric traits include birth weight, body weight, height and BMI at age 3, 5, 7, 11 and 14 years. | Fetal sex, age, first 5 PCs | Pooled and sex-stratified regressions on weighted cluster pPS |
| MoBa | EUR | (i) Birth traits include birth weight, birth length and birth BMI. (ii) Postnatal anthropometric traits include body weight, height and BMI at age 6 weeks, 3, 6 and 8 months, 1 year, 16 months, 2, 3, 5, 7, 8 years. | Fetal sex, age, first 5 PCs, batch information | (i) Main regression on weighted cluster pPS; (ii) Sensitivity analysis on unweighted pPS; (iii) Sex-specific analysis; (iv) Conditional fetal and maternal association analysis; (v) Sensitivity analysis on different thresholds for cluster variant inclusion; (vi) Follow-up analysis using sex hormone-related variants |
| BIGCS | EAS | (i) Birth traits include birth weight and birth length. (ii) Postnatal anthropometric traits include body weight, height and BMI at age 6 weeks, 6 months, 1 year and 3 years.| Fetal sex, age, first 5 PCs | (i) Main regression on weighted cluster pPS; (ii) Sensitivity analysis on unweighted pPS; (iii) Sex-specific analysis |
| JECS | EAS | (i) Birth traits include birth weight, birth length, and birth BMI. (ii) Postnatal anthropometric traits include body height and BMI at age 1 and 6 months, 1 year (early and late), 1.5, 2, 2.5, 3, 3.5 and 4 years. | NA | Inverse-variance pooling of aligned GWAS variant effects |
| EGG | Mixed | (i) The take-off phase of the pubertal growth spurt (height at age 10 in girls and 12 in boys), (ii) total pubertal growth (height gains between ages 8 and adult), (iii) late pubertal growth (height gains between ages 14 and adult), (iv) size, (v) timing, and (vi) intensity derived from the SITAR longitudinal models. | NA | Inverse-variance pooling of aligned GWAS variant effects |
| CARDIoGRAMplusC4D | EUR |	Coronary artery disease	| NA | Inverse-variance pooling of aligned GWAS variant effects |
| CKDGen | EUR | Chronic kidney disease	| NA | Inverse-variance pooling of aligned GWAS variant effects |
| GIGASTROKE | EUR| Ischemic stroke	| NA | Inverse-variance pooling of aligned GWAS variant effects |
| BBJ | EAS | Coronary artery disease | NA | Inverse-variance pooling of aligned GWAS variant effects |
| BBJ | EAS | Chronic kidney disease | NA | Inverse-variance pooling of aligned GWAS variant effects |
| GIGASTROKE | EAS | Ischemic stroke | NA | Inverse-variance pooling of aligned GWAS variant effects |
