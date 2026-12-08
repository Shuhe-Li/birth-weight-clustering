# Extract variant-level GWAS estimates and pool allele-aligned cluster effects.
# Dependencies: data.table, dplyr (>= 1.1.1), tibble and meta (>= 6.0).

# metadata_df contains trait_name, file_path and an optional strategy per file.
# "rsID" (default) match the identifier column exactly after removing an rsID suffix such as :A:G.
# "1:2" and "2:3" match chromosome:position using the specified one-based columns.
# vars is a character vector of identifiers or coordinates on the input genome build.
# Returns one row per matched GWAS record. BETA is relative to the reported EA.

extract_gwas <- function(metadata_df, vars) {
  stopifnot(all(c("trait_name", "file_path") %in% names(metadata_df)))
  if (!"strategy" %in% names(metadata_df)) metadata_df$strategy <- "rsID"
  if (!nrow(metadata_df) || anyNA(metadata_df$trait_name) ||
    any(!nzchar(metadata_df$trait_name)) || anyDuplicated(metadata_df$trait_name)) {
    stop("Supply one GWAS file per uniquely named trait.")
  }
  vars <- unique(as.character(vars))
  vars <- vars[!is.na(vars) & nzchar(vars)]
  if (!length(vars)) stop("Supply at least one variant identifier or coordinate.")

  # Aliases are case-insensitive. Prefer explicit summary-statistic field names.
  aliases <- list(
    rsID = c("rsID", "rs_id", "MarkerName", "SNP", "ID", "variant", "variant_id"),
    CHR = c("CHR", "#CHROM", "chromosome", "chrom", "Chromsome"),
    POS = c("POS", "position", "bp", "base_pair_location", "Pos_b37"),
    EA = c(
      "EA", "A1", "Allele1", "Tested_Allele", "effect_allele",
      "EffectAllele", "ALT", "inc_allele"
    ),
    OA = c(
      "OA", "NEA", "A0", "A2", "Allele2", "Other_Allele", 
      "NonEffectAllele", "REF"),
    BETA = c("BETA", "Beta-A1", "Effect", "EFFECT_SIZE", "LogOR", "beta_0"),
    SE = c("SE", "StdErr", "standard_error", "EFFECT_SIZE_SD", "se_0"),
    P = c("P", "P-value", "P.value", "Pvalue", "p_value", "Pval")
  )
  empty <- tibble::tibble(
    trait = character(), rsID = character(), CHR = character(), POS = character(),
    EA = character(), OA = character(), BETA = double(), SE = double(), P = double()
  )

  read_trait <- function(i) {
    trait <- as.character(metadata_df$trait_name[[i]])
    path <- as.character(metadata_df$file_path[[i]])
    strategy <- as.character(metadata_df$strategy[[i]])
    by_rsid <- strategy %in% c("rsID")
    if (!by_rsid && !strategy %in% c("1:2", "2:3")) {
      stop("Unknown extraction strategy for ", trait, ": ", strategy)
    }
    if (!file.exists(path)) stop("Missing GWAS file for ", trait, ": ", path)
    if (endsWith(tolower(path), ".zip")) {
      members <- utils::unzip(path, list = TRUE)$Name
      members <- members[!endsWith(members, "/")]
      if (length(members) != 1L) stop("Expected one summary-statistics file in ", path)
      unpacked <- tempfile("gwas-")
      dir.create(unpacked)
      on.exit(unlink(unpacked, recursive = TRUE), add = TRUE)
      utils::unzip(path, files = members, exdir = unpacked, junkpaths = TRUE)
      path <- file.path(unpacked, basename(members))
    }
    con <- gzfile(path, open = "rt") # Reads plain text and gzip.
    on.exit(close(con), add = TRUE, after = FALSE)
    header <- readLines(con, n = 1L, warn = FALSE)
    if (!length(header)) stop("Missing header for ", trait, ": ", path)
    header <- sub("^\ufeff", "", header)
    sep <- if (grepl("\t", header, fixed = TRUE)) "\t" else " "
    headers <- names(data.table::fread(text = paste0(header, "\n"), sep = sep, header = TRUE))
    fields <- vapply(aliases, function(candidates) {
      indices <- match(tolower(candidates), tolower(headers), nomatch = 0L)
      headers[indices[indices > 0L][1L]]
    }, character(1))
    if (by_rsid) {
      if (is.na(fields["rsID"])) stop("No rsID column recognised for ", trait, ": ", path)
      wanted <- vars
    } else {
      pair <- if (strategy == "1:2") 1:2 else 2:3
      if (length(headers) < max(pair)) stop("Missing coordinate columns for ", trait)
      fields[c("CHR", "POS")] <- headers[pair]
      wanted <- sub("^chr", "", vars, ignore.case = TRUE)
    }

    # Read bounded blocks so genome-wide inputs need not fit in memory.
    blocks <- list(empty)
    repeat {
      lines <- readLines(con, n = 50000L, warn = FALSE)
      if (!length(lines)) break
      rows <- data.table::fread(
        text = paste(c(header, lines, ""), collapse = "\n"), sep = sep, header = TRUE,
        select = unique(unname(fields[!is.na(fields)])), colClasses = "character",
        na.strings = c("NA", "."), fill = TRUE, showProgress = FALSE
      )
      field <- function(name) {
        column <- fields[[name]]
        if (is.na(column)) rep(NA_character_, nrow(rows)) else rows[[column]]
      }
      rsid <- sub("^(rs[^:]+):.*$", "\\1", field("rsID"))
      chr <- sub("^chr", "", field("CHR"), ignore.case = TRUE)
      pos <- field("POS")
      key <- if (by_rsid) rsid else paste(chr, pos, sep = ":")
      keep <- key %in% wanted
      if (!any(keep)) next
      blocks[[length(blocks) + 1L]] <- tibble::tibble(
        trait = trait, rsID = rsid[keep], CHR = chr[keep], POS = pos[keep],
        EA = toupper(field("EA")[keep]), OA = toupper(field("OA")[keep]),
        BETA = as.numeric(field("BETA")[keep]), SE = as.numeric(field("SE")[keep]),
        P = as.numeric(field("P")[keep])
      )
    }
    dplyr::bind_rows(blocks)
  }

  dplyr::bind_rows(lapply(seq_len(nrow(metadata_df)), read_trait))
}

# Match GWAS records to cluster membership by rsID or ChrPos (chromosome:position).
# beta is per birth-weight-increasing allele. SE is taken from the GWAS when
# available, otherwise inferred from the reported effect and its two-sided P.
align_cluster_effects <- function(gwas, clusters, by = c("rsID", "ChrPos")) {
  by <- match.arg(by)
  reference <- dplyr::select(
    clusters, dplyr::all_of(c(by, "group", "BW_inc_Allele", "Ref_Allele")),
    dplyr::any_of(c("Variant", "Gene"))
  )
  reference$BW_inc_Allele <- toupper(reference$BW_inc_Allele)
  reference$Ref_Allele <- toupper(reference$Ref_Allele)
  if (by == "rsID") {
    # JECS uses the first GWAS record for each rsID, in file order.
    gwas <- dplyr::distinct(gwas, trait, rsID, .keep_all = TRUE)
  } else {
    gwas <- dplyr::filter(gwas, !is.na(CHR), !is.na(POS))
    gwas$ChrPos <- paste(gwas$CHR, gwas$POS, sep = ":")
    reference$ChrPos <- sub("^chr", "", reference$ChrPos, ignore.case = TRUE)
  }

  aligned <- dplyr::inner_join(gwas, reference,
    by = by, na_matches = "never",
    relationship = "many-to-many"
  )
  aligned$beta <- with(aligned, dplyr::case_when(
    EA == BW_inc_Allele & OA == Ref_Allele ~ BETA,
    OA == BW_inc_Allele & EA == Ref_Allele ~ -BETA,
    TRUE ~ NA_real_
  ))
  aligned$se <- aligned$SE
  infer <- with(aligned, is.na(SE) & is.finite(P) & P > 0 & P < 1)
  aligned$se[infer] <- abs(aligned$BETA[infer] / stats::qnorm(aligned$P[infer] / 2))
  aligned$variant_id <- aligned[[by]]
  aligned <- dplyr::filter(aligned, is.finite(beta))
  dplyr::distinct(aligned, trait, group, variant_id, BW_inc_Allele, Ref_Allele,
    .keep_all = TRUE
  )
}

# Pool variants within each observed trait and cluster using inverse-variance
# weights. A group with no usable SE has n_snp = 0 and missing estimates.
meta_analyse_clusters <- function(aligned) {
  pool <- function(rows) {
    usable <- rows[is.finite(rows$beta) & is.finite(rows$se) & rows$se > 0, ]
    if (!nrow(usable)) {
      # Emit one row only if the input contains an observed group.
      count <- if (nrow(rows)) 0L else integer()
      return(tibble::tibble(
        n_snp = count, beta = NA_real_, se = NA_real_,
        p = NA_real_, lower = NA_real_, upper = NA_real_
      ))
    }
    fit <- meta::metagen(
      TE = usable$beta, seTE = usable$se, studlab = usable$variant_id,
      sm = "MD", common = TRUE, random = FALSE, method.tau = "DL", level = 0.95,
      level.ma = 0.95
    )
    tibble::tibble(
      n_snp = fit$k, beta = fit$TE.common, se = fit$seTE.common,
      p = fit$pval.common, lower = fit$lower.common, upper = fit$upper.common
    )
  }

  aligned |>
    dplyr::reframe(pool(dplyr::pick(beta, se, variant_id)), .by = c(trait, group)) |>
    dplyr::rename(cluster = group) |>
    dplyr::mutate(P_label = dplyr::case_when(
      is.na(p) ~ NA_character_, p < 0.001 ~ "p<0.001", TRUE ~ sprintf("p=%.3f", p)
    ))
}
