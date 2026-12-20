#!/usr/bin/env Rscript

abort <- function(message) {
  stop(message, call. = FALSE)
}

parse_arguments <- function(args) {
  settings <- list(
    counts = "results/counts/ortholog_counts.tsv",
    sample_sheet = "data/metadata/sample_sheet_template.csv",
    lengths = NULL,
    out_dir = NULL,
    method = "both"
  )
  if ("--help" %in% args || "-h" %in% args) {
    cat(
      "Usage: Rscript code/s7_differential_expression.R [options]\n\n",
      "Options:\n",
      "  --counts PATH        Ortholog count matrix (default: ",
      settings$counts, ")\n",
      "  --sample-sheet PATH  Sample metadata CSV (default: ",
      settings$sample_sheet, ")\n",
      "  --lengths PATH       Gene lengths per species from Step 6. When given,\n",
      "                       NOISeq uses reads per kilobase instead of raw counts,\n",
      "                       and DESeq2 keeps raw counts but adjusts for length\n",
      "  --out-dir PATH       Result directory (default: results/differential, or\n",
      "                       results/differential/length_corrected with --lengths)\n",
      "  --method METHOD      both, noiseq, or deseq2 (default: both)\n\n",
      "If the count matrix has Dmel columns, NOISeq also compares Dsec Taiwan with\n",
      "Dmel Taiwan, using simulated Dmel lanes. DESeq2 never uses Dmel.\n",
      sep = ""
    )
    return(NULL)
  }

  option_names <- c("--counts", "--sample-sheet", "--lengths", "--out-dir", "--method")
  index <- 1L
  while (index <= length(args)) {
    option <- args[[index]]
    if (!option %in% option_names) {
      abort(paste("Unknown option:", option))
    }
    if (index == length(args)) {
      abort(paste("Missing value for", option))
    }
    value <- args[[index + 1L]]
    setting <- switch(
      option,
      "--counts" = "counts",
      "--sample-sheet" = "sample_sheet",
      "--lengths" = "lengths",
      "--out-dir" = "out_dir",
      "--method" = "method"
    )
    settings[[setting]] <- value
    index <- index + 2L
  }

  settings$method <- tolower(settings$method)
  if (!settings$method %in% c("both", "noiseq", "deseq2")) {
    abort("--method must be one of: both, noiseq, deseq2.")
  }
  if (is.null(settings$out_dir)) {
    settings$out_dir <- if (is.null(settings$lengths)) {
      "results/differential"
    } else {
      "results/differential/length_corrected"
    }
  }
  settings
}

normalize_species <- function(values) {
  normalized <- gsub("[^a-z]", "", tolower(values))
  aliases <- c(
    dmel = "Dmel",
    dmelanogaster = "Dmel",
    drosophilamelanogaster = "Dmel",
    dsec = "Dsec",
    dsechellia = "Dsec",
    drosophilasechellia = "Dsec",
    dsim = "Dsim",
    dsimulans = "Dsim",
    drosophilasimulans = "Dsim"
  )
  result <- unname(aliases[normalized])
  if (anyNA(result)) {
    invalid <- unique(values[is.na(result)])
    abort(paste0("Unknown species in sample sheet: ", paste(invalid, collapse = ", ")))
  }
  result
}

read_sample_sheet <- function(path) {
  if (!file.exists(path)) {
    abort(paste("Sample sheet does not exist:", path))
  }
  samples <- read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8-BOM"
  )
  required <- c("run_accession", "species", "population", "sex", "library_id")
  missing <- setdiff(required, names(samples))
  if (length(missing) > 0L) {
    abort(paste(
      "Sample sheet is missing required columns:",
      paste(missing, collapse = ", "),
      "(Step 7 needs library_id to combine technical lanes for DESeq2.)"
    ))
  }

  samples$run_accession <- toupper(trimws(as.character(samples$run_accession)))
  samples$species <- normalize_species(trimws(as.character(samples$species)))
  samples$population <- trimws(as.character(samples$population))
  samples$sex <- tolower(trimws(as.character(samples$sex)))
  samples$library_id <- trimws(as.character(samples$library_id))

  if (anyNA(samples$run_accession) || any(samples$run_accession == "")) {
    abort("Sample sheet contains an empty run_accession.")
  }
  if (anyDuplicated(samples$run_accession)) {
    abort("Sample sheet contains duplicate run_accession values.")
  }
  if (anyNA(samples$library_id) || any(samples$library_id == "")) {
    abort("Every sample-sheet row must have a non-empty library_id.")
  }
  if (any(!samples$population %in% c("Taiwan", "Japan"))) {
    abort("Step 7 expects population values Taiwan or Japan.")
  }
  if (any(!samples$sex %in% c("male", "female"))) {
    abort("Step 7 expects sex values male or female.")
  }
  samples
}

read_ortholog_counts <- function(path) {
  if (!file.exists(path)) {
    abort(paste("Ortholog count matrix does not exist:", path))
  }
  table <- read.delim(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )
  if (ncol(table) < 2L) {
    abort("Ortholog count matrix must have an ID column and at least one sample.")
  }
  if (names(table)[1L] != "ortholog_id") {
    abort("First column in the merged count matrix must be named ortholog_id.")
  }
  ortholog_ids <- trimws(as.character(table[[1L]]))
  if (anyNA(ortholog_ids) || any(ortholog_ids == "")) {
    abort("Ortholog count matrix contains an empty ortholog ID.")
  }
  if (anyDuplicated(ortholog_ids)) {
    abort("Ortholog count matrix contains duplicate ortholog IDs.")
  }
  sample_names <- names(table)[-1L]
  if (anyDuplicated(sample_names) || any(sample_names == "")) {
    abort("Ortholog count matrix has empty or duplicate sample column names.")
  }

  count_matrix <- as.matrix(table[, -1L, drop = FALSE])
  suppressWarnings(storage.mode(count_matrix) <- "numeric")
  if (any(!is.finite(count_matrix))) {
    abort("Count matrix contains missing or non-numeric values.")
  }
  if (any(count_matrix < 0) || any(count_matrix != floor(count_matrix))) {
    abort("DESeq2 requires non-negative integer counts in the merged matrix.")
  }
  if (any(count_matrix > .Machine$integer.max)) {
    abort("Count values exceed R's supported integer range.")
  }
  storage.mode(count_matrix) <- "integer"
  rownames(count_matrix) <- ortholog_ids
  count_matrix
}

read_gene_lengths <- function(path, ortholog_ids) {
  if (!file.exists(path)) {
    abort(paste("Gene length table does not exist:", path))
  }
  table <- read.delim(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )
  missing <- setdiff(c("ortholog_id", "Dsec", "Dsim"), names(table))
  if (length(missing) > 0L) {
    abort(paste("Gene length table lacks columns:", paste(missing, collapse = ", ")))
  }
  if (!identical(trimws(as.character(table$ortholog_id)), ortholog_ids)) {
    abort("Gene length table and count matrix list different orthologs; rerun Step 6.")
  }
  lengths <- as.matrix(table[, intersect(c("Dmel", "Dsec", "Dsim"), names(table))])
  if (!is.numeric(lengths) || any(!is.finite(lengths)) || any(lengths <= 0)) {
    abort("Gene lengths must all be positive numbers.")
  }
  rownames(lengths) <- ortholog_ids
  lengths
}

# Divide each sample by the gene lengths of its own species. NOISeq's built-in
# length option takes one length per gene, so it cannot correct an ortholog
# whose annotated length differs between species.
reads_per_kilobase <- function(counts, lengths, species) {
  counts / (lengths[, species, drop = FALSE] / 1000)
}

validate_matrix_samples <- function(counts, samples) {
  missing_columns <- setdiff(samples$run_accession, colnames(counts))
  unknown_columns <- setdiff(colnames(counts), samples$run_accession)
  if (length(missing_columns) > 0L || length(unknown_columns) > 0L) {
    details <- c()
    if (length(missing_columns) > 0L) {
      details <- c(
        details,
        paste("missing count columns:", paste(missing_columns, collapse = ", "))
      )
    }
    if (length(unknown_columns) > 0L) {
      details <- c(
        details,
        paste("count columns absent from sample sheet:", paste(unknown_columns, collapse = ", "))
      )
    }
    abort(paste("Sample/count columns do not match;", paste(details, collapse = "; ")))
  }
  samples[match(colnames(counts), samples$run_accession), , drop = FALSE]
}

project_samples <- function(samples) {
  selected <- samples[samples$species %in% c("Dsec", "Dsim"), , drop = FALSE]
  if (!any(selected$species == "Dsec") || !any(selected$species == "Dsim")) {
    abort("Project comparisons require both Dsec and Dsim samples.")
  }
  if (any(selected$species == "Dsim" & selected$population != "Japan")) {
    abort("The project scope expects Dsim samples from Japan only.")
  }
  if (!all(c("Japan", "Taiwan") %in% selected$population[selected$species == "Dsec"])) {
    abort("The project scope requires Dsec samples from both Japan and Taiwan.")
  }
  expected <- rbind(
    expand.grid(
      species = "Dsec",
      population = c("Japan", "Taiwan"),
      sex = c("female", "male"),
      stringsAsFactors = FALSE
    ),
    expand.grid(
      species = "Dsim",
      population = "Japan",
      sex = c("female", "male"),
      stringsAsFactors = FALSE
    )
  )
  observed <- unique(selected[, c("species", "population", "sex")])
  key <- function(data) {
    paste(data$species, data$population, data$sex, sep = "\r")
  }
  missing_groups <- setdiff(key(expected), key(observed))
  if (length(missing_groups) > 0L) {
    abort(paste(
      "Missing project sample groups:",
      paste(gsub("\r", "/", missing_groups, fixed = TRUE), collapse = ", ")
    ))
  }
  selected
}

condition_label <- function(species, population) {
  ifelse(
    species == "Dsec" & population == "Japan",
    "Dsec_Japan",
    ifelse(
      species == "Dsec" & population == "Taiwan",
      "Dsec_Taiwan",
      ifelse(
        species == "Dsim" & population == "Japan",
        "Dsim_Japan",
        ifelse(species == "Dmel" & population == "Taiwan", "Dmel_Taiwan", NA_character_)
      )
    )
  )
}

write_result_table <- function(result, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(
    result,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}

run_noiseq_contrast <- function(
  expression,
  samples,
  test_group,
  reference_group,
  sex,
  comparison
) {
  group <- condition_label(samples$species, samples$population)
  keep <- samples$sex == sex & group %in% c(test_group, reference_group)
  selected_samples <- samples[keep, , drop = FALSE]
  selected_groups <- group[keep]
  group_sizes <- table(factor(selected_groups, levels = c(test_group, reference_group)))
  if (any(group_sizes < 2L)) {
    abort(paste(
      "NOISeq technical-replicate comparison needs at least two lanes per group:",
      comparison, sex
    ))
  }

  sample_ids <- selected_samples$run_accession
  factors <- data.frame(
    condition = factor(selected_groups, levels = c(test_group, reference_group)),
    row.names = sample_ids
  )
  noi_data <- NOISeq::readData(
    data = expression[, sample_ids, drop = FALSE],
    factors = factors
  )
  noi_result <- NOISeq::noiseq(
    input = noi_data,
    k = 0.5,
    norm = "uqua",
    replicates = "technical",
    factor = "condition",
    conditions = c(test_group, reference_group),
    lc = 0
  )
  result <- as.data.frame(noi_result@results[[1L]], check.names = FALSE)
  result$ortholog_id <- rownames(result)
  if (!"prob" %in% names(result)) {
    abort("NOISeq returned no probability column named 'prob'.")
  }
  result$comparison <- comparison
  result$sex <- sex
  result$test_group <- test_group
  result$reference_group <- reference_group
  result$prob_ge_0.95 <- !is.na(result$prob) & result$prob >= 0.95
  leading <- c(
    "ortholog_id", "comparison", "sex", "test_group", "reference_group"
  )
  result <- result[, c(leading, setdiff(names(result), leading)), drop = FALSE]
  result
}

# Dmel has one lane per sex, so NOISeq cannot measure its technical noise. Like
# the paper (NOISeq-sim), draw artificial lanes from that lane. The depth (20% of
# the lane, varying by 2 points) is NOISeq's default; three lanes match Dsec.
simulate_lanes <- function(counts, sample, n_lanes = 3L, fraction = 0.2, spread = 0.02) {
  lane <- counts[, sample$run_accession]
  simulated <- vapply(seq_len(n_lanes), function(index) {
    depth <- round(stats::runif(1L, fraction - spread, fraction + spread) * sum(lane))
    stats::rmultinom(1L, size = depth, prob = lane)[, 1L]
  }, integer(length(lane)))
  dimnames(simulated) <- list(
    rownames(counts), paste0(sample$run_accession, "_sim", seq_len(n_lanes))
  )
  simulated
}

run_noiseq_dmel <- function(counts, samples, lengths, sex) {
  dmel <- samples[samples$species == "Dmel" & samples$sex == sex, , drop = FALSE]
  dsec <- samples[
    samples$species == "Dsec" & samples$population == "Taiwan" & samples$sex == sex,
    ,
    drop = FALSE
  ]
  if (nrow(dmel) != 1L) {
    abort(paste("Expected exactly one Dmel lane for", sex, "but found", nrow(dmel)))
  }
  set.seed(1L)
  simulated <- simulate_lanes(counts, dmel)
  pair_samples <- rbind(dsec, dmel[rep(1L, ncol(simulated)), , drop = FALSE])
  pair_samples$run_accession <- c(dsec$run_accession, colnames(simulated))
  expression <- cbind(counts[, dsec$run_accession, drop = FALSE], simulated)
  if (!is.null(lengths)) {
    expression <- reads_per_kilobase(expression, lengths, pair_samples$species)
  }
  run_noiseq_contrast(
    expression, pair_samples, "Dsec_Taiwan", "Dmel_Taiwan", sex,
    "dsec_taiwan_vs_dmel_taiwan"
  )
}

collapse_lanes <- function(counts, samples) {
  library_ids <- unique(samples$library_id)
  metadata_fields <- c("species", "population", "sex")
  library_metadata <- lapply(library_ids, function(library_id) {
    rows <- samples[samples$library_id == library_id, , drop = FALSE]
    for (field in metadata_fields) {
      if (length(unique(rows[[field]])) != 1L) {
        abort(paste(
          "library_id", library_id, "has inconsistent", field, "metadata."
        ))
      }
    }
    rows[1L, c("library_id", metadata_fields), drop = FALSE]
  })
  library_metadata <- do.call(rbind, library_metadata)
  rownames(library_metadata) <- library_metadata$library_id

  aggregated_counts <- do.call(
    cbind,
    lapply(library_ids, function(library_id) {
      lane_ids <- samples$run_accession[samples$library_id == library_id]
      rowSums(counts[, lane_ids, drop = FALSE])
    })
  )
  if (is.null(dim(aggregated_counts))) {
    aggregated_counts <- matrix(aggregated_counts, ncol = 1L)
  }
  dimnames(aggregated_counts) <- list(rownames(counts), library_ids)
  storage.mode(aggregated_counts) <- "integer"
  library_metadata <- library_metadata[
    match(library_ids, library_metadata$library_id),
    ,
    drop = FALSE
  ]
  list(counts = aggregated_counts, metadata = library_metadata)
}

run_deseq2 <- function(counts, samples, out_dir, lengths = NULL) {
  collapsed <- collapse_lanes(counts, samples)
  metadata <- collapsed$metadata
  metadata$species <- factor(metadata$species, levels = c("Dsec", "Dsim"))
  metadata$population <- factor(metadata$population, levels = c("Japan", "Taiwan"))
  metadata$sex <- factor(metadata$sex, levels = c("female", "male"))
  rownames(metadata) <- metadata$library_id
  colnames(collapsed$counts) <- metadata$library_id

  design_matrix <- stats::model.matrix(
    ~ sex + population + species,
    data = metadata
  )
  if (qr(design_matrix)$rank < ncol(design_matrix)) {
    abort("DESeq2 design is not full rank; inspect species/population metadata.")
  }
  if (nrow(design_matrix) <= ncol(design_matrix)) {
    abort("DESeq2 design has no residual degrees of freedom after lane collapsing.")
  }
  if (!any(rowSums(collapsed$counts) > 0L)) {
    abort("No non-zero counts remain after lane collapsing.")
  }

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = collapsed$counts,
    colData = metadata,
    design = ~ sex + population + species
  )
  if (!is.null(lengths)) {
    # DESeq2 needs integer counts, so lengths go in as a separate matrix that it
    # combines with sequencing depth (the same slot tximport uses).
    library_lengths <- lengths[, as.character(metadata$species), drop = FALSE]
    dimnames(library_lengths) <- dimnames(collapsed$counts)
    SummarizedExperiment::assay(
      dds, "avgTxLength", withDimnames = FALSE
    ) <- library_lengths
  }
  dds <- DESeq2::DESeq(dds, quiet = TRUE)

  contrasts <- list(
    list(
      name = "dsec_japan_vs_dsim_japan",
      contrast = c("species", "Dsec", "Dsim")
    ),
    list(
      name = "dsec_taiwan_vs_dsec_japan",
      contrast = c("population", "Taiwan", "Japan")
    )
  )
  for (item in contrasts) {
    result <- as.data.frame(
      DESeq2::results(
        dds,
        contrast = item$contrast,
        independentFiltering = FALSE
      )
    )
    result$ortholog_id <- rownames(result)
    result$comparison <- item$name
    result$test_group <- if (item$name == "dsec_japan_vs_dsim_japan") {
      "Dsec_Japan"
    } else {
      "Dsec_Taiwan"
    }
    result$reference_group <- if (item$name == "dsec_japan_vs_dsim_japan") {
      "Dsim_Japan"
    } else {
      "Dsec_Japan"
    }
    leading <- c("ortholog_id", "comparison", "test_group", "reference_group")
    result <- result[, c(leading, setdiff(names(result), leading)), drop = FALSE]
    output_path <- file.path(
      out_dir,
      paste0("DESeq2_", item$name, ".tsv")
    )
    write_result_table(result, output_path)
    message("Wrote ", output_path)
  }
}

main <- function() {
  settings <- parse_arguments(commandArgs(trailingOnly = TRUE))
  if (is.null(settings)) {
    return(invisible(NULL))
  }
  if (settings$method %in% c("both", "noiseq") &&
      !requireNamespace("NOISeq", quietly = TRUE)) {
    abort("NOISeq is required. Install it in the active R environment first.")
  }
  if (settings$method %in% c("both", "deseq2") &&
      !requireNamespace("DESeq2", quietly = TRUE)) {
    abort("DESeq2 is required. Install it in the active R environment first.")
  }

  counts <- read_ortholog_counts(settings$counts)
  sample_sheet <- read_sample_sheet(settings$sample_sheet)
  unknown_columns <- setdiff(colnames(counts), sample_sheet$run_accession)
  if (length(unknown_columns) > 0L) {
    abort(paste(
      "Count columns absent from sample sheet:",
      paste(unknown_columns, collapse = ", ")
    ))
  }
  all_counts <- counts
  all_samples <- sample_sheet[
    match(colnames(counts), sample_sheet$run_accession), , drop = FALSE
  ]
  samples <- project_samples(sample_sheet)
  counts <- counts[
    ,
    colnames(counts) %in% samples$run_accession,
    drop = FALSE
  ]
  samples <- validate_matrix_samples(counts, samples)
  counts <- counts[, samples$run_accession, drop = FALSE]
  dir.create(settings$out_dir, recursive = TRUE, showWarnings = FALSE)

  lengths <- NULL
  if (!is.null(settings$lengths)) {
    lengths <- read_gene_lengths(settings$lengths, rownames(counts))
    message("Correcting for gene lengths from ", settings$lengths)
  } else {
    message("Using raw counts (no gene-length correction)")
  }

  if (settings$method %in% c("both", "noiseq")) {
    noiseq_input <- counts
    if (!is.null(lengths)) {
      noiseq_input <- reads_per_kilobase(counts, lengths, samples$species)
    }
    comparisons <- list(
      list(
        name = "dsec_japan_vs_dsim_japan",
        test = "Dsec_Japan",
        reference = "Dsim_Japan"
      ),
      list(
        name = "dsec_taiwan_vs_dsec_japan",
        test = "Dsec_Taiwan",
        reference = "Dsec_Japan"
      )
    )
    if ("Dmel" %in% all_samples$species) {
      if (!is.null(lengths) && !"Dmel" %in% colnames(lengths)) {
        abort("Count matrix has Dmel but the gene length table does not; rerun Step 6.")
      }
      for (sex in c("female", "male")) {
        output_path <- file.path(
          settings$out_dir,
          paste0("NOISeq_dsec_taiwan_vs_dmel_taiwan_", sex, ".tsv")
        )
        write_result_table(
          run_noiseq_dmel(all_counts, all_samples, lengths, sex), output_path
        )
        message("Wrote ", output_path)
      }
    }
    for (comparison in comparisons) {
      for (sex in c("female", "male")) {
        result <- run_noiseq_contrast(
          noiseq_input,
          samples,
          comparison$test,
          comparison$reference,
          sex,
          comparison$name
        )
        output_path <- file.path(
          settings$out_dir,
          paste0("NOISeq_", comparison$name, "_", sex, ".tsv")
        )
        write_result_table(result, output_path)
        message("Wrote ", output_path)
      }
    }
  }

  if (settings$method %in% c("both", "deseq2")) {
    run_deseq2(counts, samples, settings$out_dir, lengths)
  }

  writeLines(
    capture.output(sessionInfo()),
    file.path(settings$out_dir, "step7_sessionInfo.txt")
  )
  invisible(NULL)
}

main()
