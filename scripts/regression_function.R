# Fit one linear model for each score and outcome. The named age_by_trait vector
# maps each outcome column to the age covariate for that measurement.

run_cluster_regression <- function(df, age_by_trait, clusters, fixed_covs) {
  traits <- names(age_by_trait)

  missing_cols <- setdiff(c(traits, clusters, age_by_trait, fixed_covs), names(df))
  if (length(missing_cols)) stop("Missing model columns: ", paste(missing_cols, collapse = ", "))

  results <- list()
  for (cl in clusters) {
    for (tr in traits) {
      predictors <- c(cl, age_by_trait[[tr]], fixed_covs)
      formula <- stats::reformulate(predictors, response = tr)
      fit <- tryCatch(
        stats::lm(formula, data = df, na.action = stats::na.exclude),
        error = function(e) stop("Cannot fit ", tr, " with ", cl, ": ", conditionMessage(e))
      )
      coefs <- coef(summary(fit))
      if (!cl %in% rownames(coefs)) stop("Score coefficient is not estimable: ", tr, " ~ ", cl)
      ci <- stats::confint(fit, parm = cl, level = 0.95)
      p <- unname(coefs[cl, "Pr(>|t|)"])
      results[[length(results) + 1L]] <- data.frame(
        trait = tr, cluster = cl, beta = unname(coefs[cl, "Estimate"]),
        SE = unname(coefs[cl, "Std. Error"]), ci_lower = ci[1], ci_upper = ci[2],
        p_value = p, n_obs = stats::nobs(fit)
      )
    }
  }
  dplyr::bind_rows(results)
}
