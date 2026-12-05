# Construct cluster-partitioned polygenic scores from indexed GRCh37 BGENs.
# clusters is a character vector of instrument names. For each name, index_path
# holds <name>_snp.txt and <name>_weight.txt. Use a separate
# working directory per cohort. Both index_bgen and perl must be on PATH.
# Returns id and one raw score column per instrument.
# Intermediate files are stored in dosage/ and grs/.
# For each cluster and autosome, `index_bgen` looks up the listed variants 
# by position and allele pair. Each column in the dosage file counts
# copies of the second allele in its output header. 
# Seen in [index_bgen documentation](https://github.com/rnbeaumont/index_bgen)

library(dplyr)
library(readr)
library(purrr)
library(glue)

calculate_pps <- function(bgen_and_sample_path, index_path, clusters,
                          grs_pl = file.path(index_path, "generate_GRS.pl")) {

  bgen_and_sample_path <- normalizePath(bgen_and_sample_path, winslash = "/", mustWork = TRUE)
  index_path <- normalizePath(index_path, winslash = "/", mustWork = TRUE)

  snp_files <- file.path(index_path, paste0(clusters, "_snp.txt"))
  weight_files <- file.path(index_path, paste0(clusters, "_weight.txt"))

  chr_prefix <- file.path(bgen_and_sample_path, paste0("chr", 1:22))
  inputs <- c(
    snp_files, weight_files, grs_pl, paste0(chr_prefix, ".bgen"),
    paste0(chr_prefix, ".sample"), paste0(chr_prefix, ".bgen.index")
  )
  missing_inputs <- inputs[!file.exists(inputs)]
  if (length(missing_inputs)) stop("Missing input: ", missing_inputs[1])

  tools_needed <- c("index_bgen", "perl")
  missing_tools <- tools_needed[Sys.which(tools_needed) == ""]
  if (length(missing_tools)) stop("Executable not on PATH: ", missing_tools[1])

  dosage_path <- file.path(index_path, "dosage")
  if (!dir.exists(dosage_path)) {
    if (!dir.create(dosage_path, recursive = TRUE)) stop("Cannot create ", dosage_path)
    print("Dosage directory created")
  } else {
    print("Dosage directory already exists")
  }

  # Cluster SNP lists
  print(sprintf("Search SNP files: %s", snp_files))

  # Extract each cluster across autosomes
  for (i in seq_along(snp_files)) {
    snp_incluster <- snp_files[i]
    cluster_name <- clusters[i]
    message(glue("Processing dosage extraction for cluster {cluster_name}..."))

    walk(1:22, function(chr) {
      out_bgen <- glue("{dosage_path}/{cluster_name}_chr{chr}.index_bgen")

      status <- system2("index_bgen", args = shQuote(c(
        "-bgen",       glue("{bgen_and_sample_path}/chr{chr}.bgen"),
        "-sample",     glue("{bgen_and_sample_path}/chr{chr}.sample"),
        "-index-file", glue("{bgen_and_sample_path}/chr{chr}.bgen.index"),
        "-snps",       snp_incluster,
        "-out",        out_bgen,
        "-chr",        chr
      )))
      if (status != 0L) stop(glue("Dosage extraction failed for {clusters[i]}, chr{chr}"))
    })
  }

  # Set up path
  grs_path <- file.path(index_path, "grs")
  if (!dir.exists(grs_path)) {
    if (!dir.create(grs_path, recursive = TRUE)) stop("Cannot create ", grs_path)
    print("GRS directory created")
  } else {
    print("GRS directory already exists")
  }

  # Cluster weights
  print(sprintf("Search weight files: %s", weight_files))

  # Prepare an empty tibble for GRS results
  grs_table <- tibble(id = character())

  # Score each cluster
  for (i in seq_along(weight_files)) {
    weight_incluster <- weight_files[i]
    cluster_name <- clusters[i]
    message(glue("Calculating GRS for cluster {cluster_name}..."))

    # Run Perl for each chromosome and cluster
    grs_files <- map_chr(1:22, function(chr) {
      in_dosage <- glue("{dosage_path}/{cluster_name}_chr{chr}.index_bgen")
      out_grs <- glue("{grs_path}/{cluster_name}_chr{chr}.grs")

      status <- system2("perl", args = shQuote(c(
        grs_pl,
        "--weights", weight_incluster,
        "--dosages", in_dosage,
        "--grs", out_grs
      )))
      if (status != 0L) stop(glue("Scoring failed for {cluster_name}, chr{chr}"))
      return(out_grs)
    })

    # Aggregate results for each cluster
    cluster_final <- grs_files %>%
      map(~ read_tsv(.x, col_types = cols(id = col_character(), score = col_double()))) %>%
      reduce(left_join, by = "id") %>%
      mutate(!!cluster_name := rowSums(select(., -id), na.rm = TRUE)) %>%
      select(id, all_of(cluster_name))

    # Merge into main table
    if (nrow(grs_table) == 0) {
      grs_table <- cluster_final
    } else {
      grs_table <- left_join(grs_table, cluster_final, by = "id")
    }
  }

  grs_table
}
