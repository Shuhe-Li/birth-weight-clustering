# Analysis workflow

This code-only release documents the workflow; it cannot reproduce numerical findings without externally supplied inputs. File locations below refer to the working collection and should be updated to the final publication paths. No complete fresh-session run is claimed by this template.

## Before running

Obtain the required inputs and cohort permissions described in [input_specifications.md](input_specifications.md). Configure local paths, credentials and output directories. Record the code revision, input versions, R/package versions and required external tools.

## Execution order

| Stage | Action | Current code or documentation |
| --- | --- | --- |
| 1. Prepare GWAS inputs | Standardize source formats and verify genome builds and allele fields | `Cleaned_code/trait_gwas_clean.ipynb` |
| 2. Generate clusters | Select variants, harmonise traits, prepare matrices, fit bNMF and define membership/weights | `Clustering.ipynb`; designate one verified main notebook for release |
| 3. Run local cohort analyses | Construct scores, apply cohort exclusions and fit the specified models | Executed code for the three locally analysed cohorts; add the exact cohort-to-file mapping |
| 4. Receive collaborator analyses | Record the plan version, returned-result version and reported deviations | Protocols for the two collaborator-analysed cohorts; their executed code is not assumed available |
| 5. Process outcome results | Analyse external GWAS outcomes where relevant; validate and harmonise cohort summaries | `Cleaned_code/cluster_trait_meta.ipynb`, relevant cohort/outcome code and result-processing functions |
| 6. Run sensitivity analyses | Apply the reported alternative settings/models and compare with the primary analysis | Relevant sensitivity and method-comparison code |
| 7. Generate manuscript outputs | Produce tables and figures from the finalized summaries | Relevant plotting notebooks; add the final figure/table-to-code mapping |

Stages 3 and 4 are parallel cohort branches after cluster definitions are available. A downstream-only run may start with externally supplied cluster weights and summaries whose provenance matches the intended analysis.

## Checks and local outputs

Check retained variants/traits, allele orientation, matrix ordering and missingness before fitting. Record bNMF parameters, selected run, component-label mapping and membership rule. The inspected notebook selects the top 5% of pooled variant–cluster weights, not 5% within each cluster.

For every cohort result, verify units, score scaling, model, subgroup and sample-size definitions before combination. Distinguish executed scripts from templates supplied to collaborators.

Save intermediate matrices, fitted objects, summaries and manuscript outputs locally. Keep them outside the public repository and clear notebook outputs before release. Verify the final main notebook in a fresh kernel; compare a refactored workflow with preserved reference results before calling it equivalent.
