# Functions for checking trait coverage and GWAS alignment 
# of birth weight variants.
# count_traits_per_variant() and fetch_summary_stats() were adapted 
# from gwas-partitioning/bnmf-clustering 
# https://github.com/gwas-partitioning/bnmf-clustering


count_traits_per_variant <- function(gwas_variants, ss_files, ss_size) {

  # Given a vector of variants and a named vector of summary statistics files
  # for traits to be clustered, return a data frame with a variant column and
  # one sample-size column per trait. Missing observations are NA.
  # ss_size supplies fallback sample sizes in the same order as ss_files.

  print("Assessing variant missingness across traits...")
  # Get variant list
  tmp_snp_file <- tempfile(fileext = ".txt")
  on.exit(unlink(tmp_snp_file), add = TRUE)
  write(gwas_variants, tmp_snp_file)


  variant_df_list <- lapply(seq_along(ss_files), function(i) {
    print(sprintf("...Reading %s...", names(ss_files)[i]))
    if (endsWith(ss_files[i], ".gz")) {
      first_line_cmd <- sprintf("gzip -cd %s | head -n 1", shQuote(ss_files[i]))
      df_cmd <- sprintf("gzip -cd %s | tail -n +2 | grep -wFf %s",
                        shQuote(ss_files[i]), shQuote(tmp_snp_file))
    } else if (endsWith(ss_files[i],".zip")) {
      first_line_cmd <- sprintf("unzip -p %s | head -n 1",
                                shQuote(ss_files[i]))
      df_cmd <- sprintf("unzip -p %s | tail -n +2 | grep -wFf %s ",
                        shQuote(ss_files[i]), shQuote(tmp_snp_file))
    } else {
      first_line_cmd <- sprintf("head -n 1 %s",
                                shQuote(ss_files[i]))
      df_cmd <- sprintf("tail -n +2 %s | grep -wFf %s",
                        shQuote(ss_files[i]), shQuote(tmp_snp_file))
    }

    # find headers
    first_line <- system(first_line_cmd, intern = TRUE)
    headers <- scan(text=first_line, what=character(), quiet=TRUE)
    headers <- trimws(headers)

    # read data
    df <- fread(
      cmd= df_cmd,
      header = F,
      col.names= headers,
      data.table= F,
      stringsAsFactors = F
    )

    # Find N column
    N_col <- intersect(names(df), 
                      c("TOTALSAMPLESIZE", "TotalSampleSize", 
                        "sample_size", "Neff", "N", "n"))
      if (length(N_col) == 0) { # No sample size columns
        df$N <- ss_size[[i]] # assign the value from GWAS metadata
      } else {
        df <- rename(df, N = all_of(N_col))
      }

    # Find the variant column
    variant_col <- intersect(names(df),
                            c("MarkerName", "SNP", "rsID", "ID",
                              "variant", "snp", "rs_id", "Variant"))
      if (length(variant_col) == 0) {
        df$variant <- NA_character_
      } else {
        df <- rename(df, variant = all_of(variant_col))
      } 

    # standarize the rsID
    if ("variant" %in% names(df)) {
      # Remove everything after the first colon of rsID
      df$variant <- ifelse(
        grepl("^rs", df$variant),
        sub("^(rs[^:]+).*", "\\1", df$variant), 
        df$variant
      )}

    # remove duplicate rsID   
    df <- df %>% distinct(variant, .keep_all = TRUE)
    print(sprintf("...Finding %s SNPs ...", nrow(df)))
    return(df)
  })

  # only include variant, N
  variant_df_list_clean <- lapply(variant_df_list, function(df) {
  df %>% select("variant", "N")
    })
  
  # make dataframe of Ns
  df_N <- variant_df_list_clean %>%
    setNames(names(ss_files)) %>%
    bind_rows(.id="trait") %>%   
    pivot_wider(names_from="trait", values_from="N") %>%
    data.frame()

  return(df_N)
}


fetch_summary_stats <- function(df_variants, trait_ss_files, trait_ss_size) {

  # Given a final (pruned & proxied) set of variants to be clustered, 
  # fetch z-scores and sample size info from summary statistics for each of a 
  # series of traits
  # INPUTS:
  #   - df_variants: data frame with variant, BW_inc_Allele, and Ref_Allele;
  #     reference allele columns should be uppercase
  #   - trait_ss_files: named vector of trait summary statistic filepaths
  #   - trait_ss_size: named fallback sample sizes, indexed by trait name
  # Trait column aliases are recognised below for variant, EA, OA, beta, se,
  # P, and N. If all retained SE values are missing, z-scores use beta and P.
  # OUTPUT: z_mat and N_mat (variants by traits), and minP_vec (minimum P per
  # trait). Incomplete observations are dropped before reshaping.


    # helper function to read trait GWAS
    read_single_trait <- function(trait, variant_df) {
        # Read/filter/process summary statistics for a single trait
        print(paste0("Processing ", trait, "..."))
        
        if (endsWith(trait_ss_files[[trait]],".gz")) {
          first_line_cmd <- sprintf("gzip -cd %s | head -n 1", 
                                    shQuote(trait_ss_files[[trait]]))
          df_cmd <- sprintf("gzip -cd %s | tail -n +2 | grep -wFf %s ", 
                            shQuote(trait_ss_files[[trait]]), 
                            shQuote(tmp_snp_file))        
        } else if (endsWith(trait_ss_files[[trait]],".zip")) {
            first_line_cmd <- sprintf("unzip -p %s | head -n 1", 
                                      shQuote(trait_ss_files[[trait]]))
            df_cmd <- sprintf("unzip -p %s | tail -n +2 | grep -wFf %s ",
                              shQuote(trait_ss_files[[trait]]), 
                              shQuote(tmp_snp_file))
        } else {
            first_line_cmd <- sprintf("head -n 1 %s", 
                                      shQuote(trait_ss_files[[trait]]))
            df_cmd <- sprintf("tail -n +2 %s | grep -wFf %s", 
                              shQuote(trait_ss_files[[trait]]), 
                              shQuote(tmp_snp_file))
        }
        
        # find headers
        first_line <- system(first_line_cmd, intern = TRUE)
        headers <- scan(text=first_line, what=character(), quiet=TRUE)
        headers <- trimws(headers)
        
        # read data
        df <- fread(cmd= df_cmd,
                    header= F,         
                    col.names= headers,       
                    data.table= F,
                    stringsAsFactors= F
                    )
        
        # Find N column
        N_col <- intersect(names(df), 
                          c("TOTALSAMPLESIZE", "TotalSampleSize", 
                          "sample_size", "Neff", "N", "n"))
          if (length(N_col) == 0) { # No sample size columns
            df$N <- trait_ss_size[[trait]] # assign the value from GWAS size
          } else {
            df <- rename(df, N = all_of(N_col))
          }
        
        # Find the variant column
        variant_col <- intersect(names(df), 
                                c("MarkerName", "SNP", "rsID", "ID", 
                                "variant", "snp", "rs_id", "Variant"))
          if (length(variant_col) == 0) {
            df$variant <- NA_character_
          } else {
            df <- rename(df, variant = all_of(variant_col))
          } 
        
        # standarize the rsID
        if ("variant" %in% names(df)) {
          # Remove everything after the first colon of rsID
          df$variant <- ifelse(
            grepl("^rs", df$variant),
            sub("^(rs[^:]+).*", "\\1", df$variant), 
            df$variant
          )}
        
        # Find the Effect Allele column
        EA_col <- intersect(names(df), 
                            c("A1", "Allele1", "Tested_Allele", "effect_allele", 
                              "EffectAllele", "ALT"))
          if (length(EA_col) == 0) {
            df$EA <- NA_character_
          } else {
            df <- df %>% rename(EA = all_of(EA_col)) %>%
                    mutate(EA = toupper(EA))
          }
        
        # Find the Other Allele column
        OA_col <- intersect(names(df), c("A0", "Allele2", "Other_Allele", "other_allele", 
                                         "NonEffectAllele", "REF"))
          if (length(OA_col) == 0) {
            df$OA <- NA_character_
          } else {
            df <- df %>% rename(OA = all_of(OA_col)) %>%
                    mutate(OA = toupper(OA))
          }
        
        # Find the Beta column
        beta_col <- intersect(names(df), c("Beta-A1", "BETA", "beta", "Beta", "Effect", "effect", "EFFECT_SIZE"))
          if (length(beta_col) == 0) {
            df$beta <- as.numeric(NA)
          } else {
            df <- df %>% rename(beta = all_of(beta_col))
          }

        # Find the SE column
        se_col <- intersect(names(df), c("StdErr", "SE", "standard_error", "stderr", "EFFECT_SIZE_SD"))
          if (length(se_col) == 0) {
            df$se <- as.numeric(NA)
          } else {
            df <- df %>% rename(se = all_of(se_col))
          }     
        
        # Find the P column
        P_col <- intersect(names(df), c("P", "p", "P-value", "P.value", "Pvalue", "p_value",
                                       "Pval", "pvalue", "PVALUE"))
          if (length(P_col) == 0) {
            df$P <- as.numeric(NA)
          } else {
            df <- df %>% rename(P = all_of(P_col))
            df$P <- as.double(df$P)
          }
        
        # remove duplicate rsID   
        df <- df %>% 
            distinct(variant, .keep_all = TRUE) %>%
            right_join(variant_df, by="variant", suffix=c(".gwas", ".trait")) %>%
            # Replace zeros with the smallest positive value, or NA if none exists.
            mutate(P = ifelse(P==0,
                              if (any(P > 0, na.rm=TRUE)) min(P[P > 0], na.rm=TRUE) else NA_real_, P),
                   se = ifelse(se==0,
                               if (any(se > 0, na.rm=TRUE)) min(se[se > 0], na.rm=TRUE) else NA_real_, se)) %>%
            select(any_of(c('variant', 'EA', 'OA', 'N', 'beta', 'se', 'P', 'BW_inc_Allele', 'Ref_Allele'))) %>%    
            subset((EA == BW_inc_Allele & OA == Ref_Allele) |
                   (EA == Ref_Allele & OA == BW_inc_Allele))  # Match alleles within each variant
        
        # compute z score
        if (all(is.na(df$se))){
          # No se -> derive the z-score by using the inverse cumulative distribution function
          df <- df %>%
            mutate(z = case_when(
            P < 1e-16 ~ sign(beta) * sqrt(2 * log(1 / P)), # prevent Inf z scores due to tiny P values
            TRUE      ~ sign(beta) * qnorm(1 - P/2)))
        } else {
            # With se -> beta divided by se
            df <- df %>%
            mutate(z = beta/se) 
        }
                  
        # Next, align z-score sign with fetal bw-raising allele
        df <- df %>%
          mutate(z = case_when(  
                   EA == BW_inc_Allele & OA == Ref_Allele ~ z,
                   OA == BW_inc_Allele & EA == Ref_Allele ~ -z,
                   TRUE ~ as.numeric(NA)  # if trait effect allele matches neither REF nor ALT from GWAS
                 )) %>%
          select(variant, z, N, P) %>%
          drop_na()  
        }
             
    # final variant list
    # pval_bonf <- 0.05/nrow(df_variants)
  
      print("Writing final SNPs to file for grepping...")
      tmp_snp_file <- tempfile(fileext = ".txt")
      on.exit(unlink(tmp_snp_file), add = TRUE)
      write(df_variants$variant, tmp_snp_file)
    
      print("Retrieving z-scores and sample sizes for each trait...")
    
      # Bind all processed trait datasets into a single "long" data frame
      trait_df_long <- lapply(names(trait_ss_files), read_single_trait, df_variants) %>%
        setNames(names(trait_ss_files)) %>%
        bind_rows(.id="trait")  
    
      # reshape the long dataframe for z scores
      z_df_wide <- trait_df_long %>%
        select(trait, variant, z) %>%
        pivot_wider(names_from="trait", values_from="z")
        
      z_mat <- as.matrix(z_df_wide[, -1])
      rownames(z_mat) <- z_df_wide$variant
    
      # reshape the long dataframe for N
      N_df_wide <- trait_df_long %>%
        select(trait, variant, N) %>%
        pivot_wider(names_from="trait", values_from="N")
        
      N_mat <- as.matrix(N_df_wide[, -1])
      rownames(N_mat) <- N_df_wide$variant
      
      # check min P for each trait
      P_df <- trait_df_long %>%
        group_by(trait) %>%
        summarise(minP=if (any(!is.na(P))) min(P, na.rm=TRUE) else NA_real_)
      
      return(
          list(
            z_mat   = z_mat,
            N_mat   = N_mat,
            minP_vec = setNames(P_df$minP, P_df$trait)
          ))
}
