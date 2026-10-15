# Functions for WLM classification and LD pruning of BW variants.
# Function ld_prune() was adapted from gwas-partitioning/bnmf-clustering
# https://github.com/gwas-partitioning/bnmf-clustering


# Define zero overlap
ci_zero_overlap_check <- function(beta, se, z = 1.96) {
  lower <- beta - z * se
  upper <- beta + z * se
  # either the whole CI is above or below 0
  (lower > 0 & upper > 0) | (lower < 0 & upper < 0)
}

# Define maternal and fetal overlap
cis_fetal_maternal_overlap <- function(beta1, se1, beta2, se2, z = 1.96) {
  lower1 <- beta1 - z * se1
  upper1 <- beta1 + z * se1
  lower2 <- beta2 - z * se2
  upper2 <- beta2 + z * se2
  # Two intervals do not overlap if one is entirely above
  # or entirely below the other
  (upper1 < lower2) | (upper2 < lower1)
}

# Classify SNPs based on fetal and maternal effects
# Reference: Warrington et al. 2019, Nat Genet
# https://doi.org/10.1038/s41588-019-0403-1
classify_snp <- function(beta_fetal, se_fetal, beta_maternal, se_maternal) {
  # 1) fetal 95% CI not overlap zero? -> fetal effect
  fetal_nozero <- ci_zero_overlap_check(beta_fetal, se_fetal)

  # 2) maternal 95% CI not overlap zero? -> maternal effect
  maternal_nozero <- ci_zero_overlap_check(beta_maternal, se_maternal)

  # 3) Fetal & maternal Overlap checks
  fetal_maternal_not_overlap <- cis_fetal_maternal_overlap(
    beta_fetal,
    se_fetal, beta_maternal, se_maternal
  )

  # 4) Check if in same direction: both positive or both negative
  same_direction <- (beta_fetal * beta_maternal) > 0

  # 5) Classify SNPs based on the above checks
  # (i) Fetal only: fetal not zero + maternal zero + not overlap with each other
  if (fetal_nozero && !maternal_nozero && fetal_maternal_not_overlap) {
    return("Fetal Only")
  }
  # (ii) Maternal only: maternal not zero + fetal zero
  # + not overlap with each other
  if (maternal_nozero && !fetal_nozero && fetal_maternal_not_overlap) {
    return("Maternal Only")
  }
  # (iii) Fetal & maternal, same direction: fetal not zero +
  # maternal nor zero + same direction
  if (fetal_nozero && maternal_nozero && same_direction) {
    return("Fetal and Maternal, Same Direction")
  }
  # (iv) Fetal & maternal, opposite direction: fetal not zero +
  # maternal nor zero + not same direction
  if (fetal_nozero && maternal_nozero && !same_direction) {
    return("Fetal and Maternal, Opposite Directions")
  }
  # (v) other will be unclassified
  return("Unclassified")
}

# LD pruning function using LDlinkR::SNPclip() and LDlinkR::LDhap()
ld_prune <- function(df_snps,
                     pop,
                     my_token,
                     r2 = 0.1,
                     maf = 0.001,
                     chr = 1:22,
                     output_dir = "./") {
  snp_clip_input <- df_snps %>%
    mutate(ChrPos = paste0("chr", Chr, ":", Pos)) %>%
    arrange(P) # retain LD correlated SNP with low P values

  df_clipped <- data.frame(
    ChrPos = as.character(),
    rsID = as.character()
  )
  for (i in chr) {
    start <- Sys.time()
    cur_chr <- snp_clip_input %>%
      filter(Chr == i)
    print(sprintf("Chr %i (%i SNPs)", i, nrow(cur_chr)))

    if (nrow(cur_chr) == 0) {
      next
    } else if (nrow(cur_chr) == 1) {
      # if only one SNP, use LDhap to get the variant info
      cur_snps <- cur_chr %>%
        pull(ChrPos)

      clipped_res <- LDlinkR::LDhap(
        snps = cur_snps,
        pop = pop,
        token = my_token,
        genome_build = "grch37",
        table_type = "variant"
      ) %>%
        mutate(Details = "Variant kept.")
    } else {
      if (between(nrow(cur_chr), 1, 5000)) { # maximum input: 5000 variants
        cur_snps <- cur_chr %>%
          pull(ChrPos)
      } else {
        print("Chromosome has >5000 SNPs; breaking into sections...")
        var_df_list <- split(cur_chr, (seq(nrow(cur_chr)) - 1) %/% 5000)
        cur_snps <- c()

        for (j in 1:length(var_df_list)) {
          print(sprintf("Pruning subset %i for chromosome %i...", j, i))
          var_df <- var_df_list[[j]]
          cur_snps_j <- var_df %>%
            pull(ChrPos)

          clipped_res_split <- LDlinkR::SNPclip(
            cur_snps_j,
            pop = pop,
            r2_threshold = r2,
            maf_threshold = maf,
            token = my_token,
            file = FALSE,
            genome_build = "grch37"
          )

          clipped_snps <- clipped_res_split %>%
            filter(Details == "Variant kept.") %>%
            pull(RS_Number)
          print(sprintf("Subset %i pruned to %i SNPs...", j, length(clipped_snps)))
          cur_snps <- c(cur_snps, clipped_snps)
        }
      }

      print(sprintf("Performing final chromosomal pruning for %i SNPs...", length(cur_snps)))
      clipped_res <- LDlinkR::SNPclip(
        cur_snps,
        pop = pop,
        r2_threshold = r2,
        maf_threshold = maf,
        token = my_token,
        file = FALSE,
        genome_build = "grch37"
      )
    }

    fwrite(
      x = clipped_res,
      file = file.path(
        output_dir,
        sprintf(
          "snpClip_results_%s_chr%i.txt",
          pop, i
        )
      ),
      quote = F,
      sep = "\t"
    )

    df_clipped_final <- clipped_res %>%
      filter(Details == "Variant kept.")
    print(sprintf(
      "Chr%i pruned from %i to %i SNPs...", i,
      nrow(cur_chr), nrow(df_clipped_final)
    ))

    end <- Sys.time()
    print(end - start)
  }
  print("Done!")
}
