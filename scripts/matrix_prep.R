# Prepare a common scaled Z-score matrix for bNMF and K-means.
# Adapted from gwas-partitioning/bnmf-clustering
# https://github.com/gwas-partitioning/bnmf-clustering

prep_z_matrix <- function(z_mat, N_mat,
                          corr_cutoff = 0.85, 
                          expand_nonnegative = TRUE) {
  # Given aligned variant-by-trait Z-score and sample-size matrices:
  # 1) perform shared pre-processing before clustering:
  # trait pruning based on correlation, and z-score scaling based on sample size
  # 2) optionally expand N x M into N x 2M non-negative values for bNMF.
  # Set expand_nonnegative=FALSE to retain signed values for K-means.

  df_traits <- data.frame(trait = colnames(z_mat))

  df_traits_filtered <- data.frame(
    trait = as.character(),
    result = as.character(),
    note = as.character()
  )

  # Prune traits by correlation (remove traits with Pearson |r| > 0.85)
  cat(sprintf(
    "\n\nPrune traits by correlation (remove traits with Pearson |r| > %.2f)\n",
    corr_cutoff
  ))
  trait_cor_mat <- cor(z_mat, use = "pairwise.complete.obs") # Trait-trait correlation matrix
  write.table(trait_cor_mat, "Traits/trait_cor_mat.txt", sep = "\t")

  # sort by max(abs(z))
  remaining_traits <- names(sort(apply(abs(z_mat), 2, max, na.rm = T),
    decreasing = T
  ))
  print(paste("Initial number of traits:", length(remaining_traits)))

  keep_traits <- c()
  df_corr_removed <- c()

  while (length(remaining_traits) > 0) {
    # append to list of traits to keep
    keep_traits <- c(keep_traits, remaining_traits[1])
    if (length(remaining_traits) == 1) {
      break
    }
    trait_cor_mat <- trait_cor_mat[remaining_traits, remaining_traits]
    print(dim(trait_cor_mat))
    to_remove <- rownames(trait_cor_mat)[abs(trait_cor_mat[, remaining_traits[1]]) >= corr_cutoff]

    # track results in dataframe
    if (length(to_remove) > 1) {
      df_corr_removed_tmp <- data.frame(
        trait = to_remove[to_remove != remaining_traits[1]],
        result = "removed (correlation)",
        note = paste("correlated w/", remaining_traits[1])
      )
      df_traits_filtered <- rbind(df_traits_filtered, df_corr_removed_tmp)
    }

    if (length(to_remove) > 1) {
      cat(paste(sprintf("Correlated trait being removed for %s:", remaining_traits[1]),
        paste(to_remove[!to_remove %in% remaining_traits[1]], collapse = "\n"), "\n",
        sep = "\n"
      ))
    }

    # remove all correlated traits from remaining list
    remaining_traits <- setdiff(
      remaining_traits,
      to_remove
    )
  }

  df_traits_filtered <- df_traits_filtered %>%
    right_join(df_traits, by = "trait") %>%
    mutate(result = ifelse(is.na(result), "trait kept", result))

  pruned_traits <- df_traits_filtered %>%
    filter(result != "trait kept") %>%
    pull(trait)
  cat(paste("Traits removed in pruning process:",
    paste(pruned_traits, collapse = "\n"),
    sep = "\n"
  ))

  cat(paste0("\nNumber of remaining traits: ", length(keep_traits), "\n"))
  print(paste0(sum(is.na(z_mat)), " missing values before corr pruning."))
  z_mat <- z_mat[, keep_traits]

  # Adjust z-scores by sample size for each variant-trait combo
  # i.e. (z = z / sqrt(medN) * mean(sqrt(medN_all_traits)))
  cat("\n\n")
  print("Performing sample size adjustment...")
  medN_vec <- apply(N_mat[, colnames(z_mat)], 2, median, na.rm = T)
  z_mat <- z_mat / sqrt(N_mat[, colnames(z_mat)]) * mean(sqrt(medN_vec))

  if (expand_nonnegative) {
    # bNMF uses separate positive and negative trait columns.
    print("Expanding z-score matrix into non-negative matrix (N-variants x 2M-traits)...")
    z_mat_pos <- z_mat
    z_mat_pos[z_mat_pos < 0] <- 0
    colnames(z_mat_pos) <- paste0(colnames(z_mat), "_pos")
    z_mat_neg <- -z_mat
    z_mat_neg[z_mat_neg < 0] <- 0
    colnames(z_mat_neg) <- paste0(colnames(z_mat), "_neg")
    final_z_mat <- cbind(z_mat_pos, z_mat_neg)
  } else {
    # K-means uses the same pruned and scaled traits with their signs intact.
    final_z_mat <- z_mat
  }

  output <- list(
    final_z_mat = final_z_mat,
    df_traits = df_traits_filtered
  )
}
