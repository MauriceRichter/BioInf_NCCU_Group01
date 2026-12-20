#!/usr/bin/env Rscript

abort <- function(message) {
  stop(message, call. = FALSE)
}

parse_arguments <- function(args) {
  settings <- list(
    counts = "results/counts/ortholog_counts.tsv",
    sample_sheet = "data/metadata/sample_sheet_template.csv",
    annotations = NULL,
    lengths = "results/counts/ortholog_counts_lengths.tsv",
    figures_dir = "results/figures",
    out_dir = "results/step8",
    top_variable = 500L
  )
  if ("--help" %in% args || "-h" %in% args) {
    cat(
      "Usage: Rscript code/s8_heatmaps.R [options]\n\n",
      "Options:\n",
      "  --counts PATH          Step 6 ortholog count matrix\n",
      "  --sample-sheet PATH    Sample metadata CSV\n",
      "  --annotations PATH     Optional TSV/CSV: ortholog_id, family, gene_name\n",
      "  --lengths PATH         Gene lengths per species from Step 6, for TPM (default:\n",
      "                         ", settings$lengths, ");\n",
      "                         use \"none\" for CPM\n",
      "  --figures-dir PATH     Figure output directory\n",
      "  --out-dir PATH         Heatmap report output directory\n",
      "  --top-variable NUMBER  Number of variable orthologs for transcriptome plot (default 500)\n\n",
      "Family labels are inferred from standard Obp/Or/Ir/Gr gene-symbol patterns.\n",
      "Use --annotations when IDs are not gene symbols.\n",
      sep = ""
    )
    return(NULL)
  }

  option_map <- c(
    "--counts" = "counts",
    "--sample-sheet" = "sample_sheet",
    "--annotations" = "annotations",
    "--lengths" = "lengths",
    "--figures-dir" = "figures_dir",
    "--out-dir" = "out_dir",
    "--top-variable" = "top_variable"
  )
  index <- 1L
  while (index <= length(args)) {
    option <- args[[index]]
    if (!option %in% names(option_map)) {
      abort(paste("Unknown option:", option))
    }
    if (index == length(args)) {
      abort(paste("Missing value for", option))
    }
    key <- unname(option_map[[option]])
    value <- args[[index + 1L]]
    if (key == "top_variable") {
      value <- suppressWarnings(as.integer(value))
      if (length(value) != 1L || is.na(value) || value < 2L) {
        abort("--top-variable must be an integer of at least 2.")
      }
    }
    settings[[key]] <- value
    index <- index + 2L
  }
  if (identical(tolower(settings$lengths), "none")) {
    settings["lengths"] <- list(NULL)
  }
  settings
}

read_table <- function(path) {
  if (!file.exists(path)) {
    abort(paste("Input file does not exist:", path))
  }
  separator <- if (grepl("\\.csv$", path, ignore.case = TRUE)) "," else "\t"
  read.delim(
    path,
    sep = separator,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = "",
    fileEncoding = "UTF-8-BOM"
  )
}

normalize_column_names <- function(names) {
  tolower(gsub("[^[:alnum:]]", "", names))
}

find_column <- function(table, candidates, description, required = TRUE) {
  table_names <- normalize_column_names(names(table))
  candidate_names <- normalize_column_names(candidates)
  index <- match(candidate_names, table_names)
  index <- index[!is.na(index)]
  if (length(index) == 0L) {
    if (!required) {
      return(NULL)
    }
    abort(paste(
      "Input is missing", description, "column; expected one of:",
      paste(candidates, collapse = ", ")
    ))
  }
  names(table)[index[[1L]]]
}

read_counts <- function(path) {
  table <- read_table(path)
  if (ncol(table) < 3L || names(table)[[1L]] != "ortholog_id") {
    abort("Count matrix needs an ortholog_id column and at least two run columns.")
  }
  ids <- trimws(as.character(table$ortholog_id))
  if (anyNA(ids) || any(ids == "") || anyDuplicated(ids)) {
    abort("Count matrix ortholog_id values must be non-empty and unique.")
  }
  counts <- as.matrix(table[, -1L, drop = FALSE])
  suppressWarnings(storage.mode(counts) <- "numeric")
  if (any(!is.finite(counts)) || any(counts < 0) || any(counts != floor(counts))) {
    abort("Count matrix must contain finite, non-negative integer counts.")
  }
  rownames(counts) <- ids
  counts
}

normalize_species <- function(values) {
  normalized <- normalize_column_names(values)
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
    abort(paste("Unknown species in sample sheet:", paste(unique(values[is.na(result)]), collapse = ", ")))
  }
  result
}

read_sample_sheet <- function(path, counts) {
  samples <- read_table(path)
  required <- c("run_accession", "species", "population", "sex", "library_id")
  missing <- setdiff(required, names(samples))
  if (length(missing) > 0L) {
    abort(paste("Sample sheet is missing columns:", paste(missing, collapse = ", ")))
  }
  samples$run_accession <- toupper(trimws(as.character(samples$run_accession)))
  samples$species <- normalize_species(as.character(samples$species))
  samples$population <- trimws(as.character(samples$population))
  samples$sex <- tolower(trimws(as.character(samples$sex)))
  samples$library_id <- trimws(as.character(samples$library_id))
  if (anyDuplicated(samples$run_accession) || any(samples$run_accession == "")) {
    abort("Sample sheet run_accession values must be non-empty and unique.")
  }
  if (any(samples$library_id == "") || anyNA(samples$library_id)) {
    abort("Sample sheet library_id values must be non-empty.")
  }

  unknown_runs <- setdiff(colnames(counts), samples$run_accession)
  if (length(unknown_runs) > 0L) {
    abort(paste(
      "Count matrix runs are absent from sample sheet:",
      paste(unknown_runs, collapse = ", ")
    ))
  }
  samples <- samples[match(colnames(counts), samples$run_accession), , drop = FALSE]
  if (!all(c("Dsec", "Dsim") %in% samples$species)) {
    abort("Heatmaps require at least Dsec and Dsim samples in the count matrix.")
  }
  samples
}

aggregate_libraries <- function(counts, samples) {
  library_ids <- unique(samples$library_id)
  aggregated <- vapply(library_ids, function(library_id) {
    columns <- samples$run_accession[samples$library_id == library_id]
    rowSums(counts[, columns, drop = FALSE])
  }, numeric(nrow(counts)))
  if (is.null(dim(aggregated))) {
    aggregated <- matrix(aggregated, ncol = 1L)
  }
  colnames(aggregated) <- library_ids
  rownames(aggregated) <- rownames(counts)
  storage.mode(aggregated) <- "numeric"

  library_metadata <- samples[match(library_ids, samples$library_id), , drop = FALSE]
  for (library_id in library_ids) {
    lane_rows <- samples[samples$library_id == library_id, , drop = FALSE]
    fields <- c("species", "population", "sex")
    if (any(vapply(fields, function(field) length(unique(lane_rows[[field]])) != 1L, logical(1)))) {
      abort(paste("Inconsistent sample metadata across lanes for", library_id))
    }
  }
  rownames(library_metadata) <- library_metadata$library_id
  list(counts = aggregated, metadata = library_metadata)
}

# Reads per kilobase, using the gene lengths of each library's own species.
reads_per_kilobase <- function(counts, species, path) {
  table <- read_table(path)
  missing <- setdiff(c("ortholog_id", species), names(table))
  if (length(missing) > 0L) {
    abort(paste("Gene length table lacks columns:", paste(missing, collapse = ", ")))
  }
  if (!identical(trimws(as.character(table$ortholog_id)), rownames(counts))) {
    abort("Gene length table and count matrix list different orthologs; rerun Step 6.")
  }
  lengths <- as.matrix(table[, unique(species), drop = FALSE])
  if (!is.numeric(lengths) || any(!is.finite(lengths)) || any(lengths <= 0)) {
    abort("Gene lengths must all be positive numbers.")
  }
  counts / (lengths[, species, drop = FALSE] / 1000)
}

read_annotations <- function(path, ids) {
  if (is.null(path)) {
    family_patterns <- c(
      Obp = "^Obp[0-9]+[[:alpha:]]+$",
      Or = "^Or([0-9]+[[:alpha:]]+|co)$",
      Ir = "^Ir[0-9]+[[:alpha:]]+$",
      Gr = "^Gr[0-9]+[[:alpha:]]+$"
    )
    family <- rep(NA_character_, length(ids))
    for (family_name in names(family_patterns)) {
      matched <- grepl(family_patterns[[family_name]], ids, ignore.case = TRUE)
      family[matched] <- family_name
    }
    recognized <- !is.na(family)
    annotations <- data.frame(
      ortholog_id = ids[recognized],
      family = tools::toTitleCase(tolower(family[recognized])),
      gene_name = ids[recognized],
      stringsAsFactors = FALSE
    )
  } else {
    table <- read_table(path)
    id_column <- find_column(table, "ortholog_id", "ortholog ID")
    family_column <- find_column(table, "family", "gene family")
    gene_column <- find_column(
      table,
      c("gene_name", "symbol", "gene"),
      "gene name",
      required = FALSE
    )
    annotations <- data.frame(
      ortholog_id = trimws(as.character(table[[id_column]])),
      family = tools::toTitleCase(tolower(trimws(as.character(table[[family_column]])))),
      gene_name = if (is.null(gene_column)) {
        trimws(as.character(table[[id_column]]))
      } else {
        trimws(as.character(table[[gene_column]]))
      },
      stringsAsFactors = FALSE
    )
    if (anyNA(annotations$ortholog_id) || any(annotations$ortholog_id == "") ||
        anyDuplicated(annotations$ortholog_id)) {
      abort("Annotation ortholog_id values must be non-empty and unique.")
    }
    if (any(!annotations$family %in% c("Obp", "Or", "Ir", "Gr", "Cheab", "Csp"))) {
      abort("Annotation family values must be Obp, Or, Ir, Gr, CheAB or Csp.")
    }
    # Heatmaps are drawn for the four large families only.
    annotations <- annotations[!annotations$family %in% c("Cheab", "Csp"), , drop = FALSE]
    annotations <- annotations[annotations$ortholog_id %in% ids, , drop = FALSE]
  }
  if (nrow(annotations) == 0L) {
    abort(paste(
      "Could not identify chemosensory families from ortholog IDs.",
      "Provide --annotations with ortholog_id, family, and optionally gene_name."
    ))
  }
  annotations
}

rank_by_sample <- function(matrix) {
  ranked <- apply(matrix, 2L, rank, ties.method = "average")
  if (is.null(dim(ranked))) {
    ranked <- base::matrix(ranked, ncol = 1L)
  }
  dimnames(ranked) <- dimnames(matrix)
  ranked
}

save_heatmap <- function(matrix, labels, title, path, palette, unit,
                         rank_plot = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  row_labels <- if (nrow(matrix) <= 100L) labels else rep("", nrow(matrix))
  row_cex <- max(0.3, min(0.75, 10 / sqrt(nrow(matrix))))
  draw <- function() {
    graphics::par(oma = c(2, 0, 2.5, 0))
    stats::heatmap(
      matrix,
      Rowv = if (nrow(matrix) > 1L) TRUE else NA,
      Colv = if (ncol(matrix) > 1L) TRUE else NA,
      scale = "none",
      col = palette,
      labRow = row_labels,
      labCol = colnames(matrix),
      cexRow = row_cex,
      cexCol = 0.75,
      margins = c(9, if (nrow(matrix) <= 100L) 9 else 4),
      xlab = "Aggregated library (technical lanes summed)"
    )
    graphics::mtext(
      if (rank_plot) "Color: low-to-high rank within gene family (yellow to red)" else
        paste0("Color: row-wise standardized log2(", unit, " + 1)"),
      side = 1,
      outer = TRUE,
      cex = 0.9
    )
    graphics::mtext(title, side = 3, line = 0.5, outer = TRUE, cex = 1.4, font = 2)
  }
  grDevices::pdf(paste0(path, ".pdf"), width = 12, height = 10, useDingbats = FALSE)
  tryCatch(draw(), finally = grDevices::dev.off())
  grDevices::png(paste0(path, ".png"), width = 12, height = 10, units = "in", res = 180)
  tryCatch(draw(), finally = grDevices::dev.off())
  message("Wrote ", path, ".pdf and ", path, ".png")
}

main <- function() {
  settings <- parse_arguments(commandArgs(trailingOnly = TRUE))
  if (is.null(settings)) {
    return(invisible(NULL))
  }
  counts <- read_counts(settings$counts)
  samples <- read_sample_sheet(settings$sample_sheet, counts)
  aggregated <- aggregate_libraries(counts, samples)

  expression <- aggregated$counts
  unit <- "CPM"
  if (!is.null(settings$lengths)) {
    expression <- reads_per_kilobase(
      expression, aggregated$metadata$species, settings$lengths
    )
    unit <- "TPM"
  }
  library_totals <- colSums(expression)
  if (any(library_totals <= 0)) {
    abort("At least one aggregated library has zero total counts.")
  }
  per_million <- sweep(expression, 2L, library_totals, "/") * 1e6
  log_expression <- log2(per_million + 1)
  annotations <- read_annotations(settings$annotations, rownames(counts))

  dir.create(settings$figures_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(settings$out_dir, recursive = TRUE, showWarnings = FALSE)
  manifest <- list()
  families <- c("Obp", "Or", "Ir", "Gr")
  rank_palette <- grDevices::colorRampPalette(c("#F7E944", "#F5A142", "#D73027"))(100)
  z_palette <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100)
  for (family in families) {
    family_annotations <- annotations[annotations$family == family, , drop = FALSE]
    family_ids <- intersect(rownames(log_expression), family_annotations$ortholog_id)
    if (length(family_ids) < 2L) {
      message("Skipping ", family, " heatmap: fewer than two annotated orthologs.")
      next
    }
    family_names <- family_annotations$gene_name[
      match(family_ids, family_annotations$ortholog_id)
    ]
    family_matrix <- log_expression[family_ids, , drop = FALSE]
    rownames(family_matrix) <- make.unique(family_names)
    rank_matrix <- rank_by_sample(family_matrix)
    save_heatmap(
      rank_matrix,
      rownames(rank_matrix),
      paste0(family, " expression ranks across available libraries"),
      file.path(settings$figures_dir, paste0("step8_heatmap_", family, "_rank")),
      rank_palette,
      unit,
      rank_plot = TRUE
    )
    manifest[[length(manifest) + 1L]] <- data.frame(
      plot = paste0("step8_heatmap_", family, "_rank"),
      family = family,
      orthologs = length(family_ids),
      libraries = ncol(family_matrix),
      normalization = paste0(
        "sum technical lanes; ", unit, "; rank within family per library"
      ),
      stringsAsFactors = FALSE
    )
  }

  row_variance <- apply(log_expression, 1L, stats::var)
  row_variance[!is.finite(row_variance)] <- 0
  selected <- names(sort(row_variance, decreasing = TRUE))[
    seq_len(min(settings$top_variable, length(row_variance)))
  ]
  variable_matrix <- log_expression[selected, , drop = FALSE]
  row_sd <- apply(variable_matrix, 1L, stats::sd)
  variable_matrix <- variable_matrix[row_sd > 0, , drop = FALSE]
  if (nrow(variable_matrix) == 0L) {
    abort("No variable orthologs are available for the transcriptome heatmap.")
  }
  row_sd <- row_sd[row_sd > 0]
  z_matrix <- sweep(variable_matrix, 1L, rowMeans(variable_matrix), "-")
  z_matrix <- sweep(z_matrix, 1L, row_sd, "/")
  save_heatmap(
    z_matrix,
    rownames(z_matrix),
    paste0("Top variable orthologs (n=", nrow(z_matrix), ")"),
    file.path(settings$figures_dir, "step8_heatmap_top_variable_orthologs"),
    z_palette,
    unit
  )

  write.table(
    aggregated$metadata,
    file.path(settings$out_dir, "step8_heatmap_samples.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  if (length(manifest) > 0L) {
    write.table(
      do.call(rbind, manifest),
      file.path(settings$out_dir, "step8_heatmap_manifest.tsv"),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
  }
  writeLines(
    c(
      "Heatmap interpretation and method",
      "",
      paste0("Orthologs in count matrix: ", nrow(counts), "."),
      paste0("Libraries after summing technical lanes: ", ncol(aggregated$counts), "."),
      paste0(
        "Species available: ",
        paste(sort(unique(aggregated$metadata$species)), collapse = ", "),
        "."
      ),
      paste0(
        "Family panels (Obp, Or, Ir, Gr) use ", unit,
        "-normalized counts ranked within"
      ),
      "each family separately for every library, analogous to the paper's",
      "within-family ranked-expression heatmaps.",
      "The transcriptome panel displays only the most variable orthologs from",
      "the one-to-one merged count matrix and is not the complete transcriptome.",
      "Unlike the paper, these plots do not use FPKM or pvclust multiscale",
      "bootstrap AU/BP values. Dmel panels appear only if Dmel runs are present",
      "in the Step 6 count matrix.",
      "Automatic family assignment accepts standard gene symbols only:",
      "Obp/Ir/Gr followed by a number and letter, or Or followed by a number",
      "and letter / Orco. Other IDs and prefix lookalikes are excluded.",
      "Automatic assignment can still be incomplete; use a curated",
      "--annotations file when the IDs or symbols require a verified mapping."
    ),
    file.path(settings$out_dir, "step8_heatmap_report.txt")
  )
  writeLines(
    capture.output(sessionInfo()),
    file.path(settings$out_dir, "step8_heatmap_sessionInfo.txt")
  )
  message("Wrote heatmap report and sample metadata under ", settings$out_dir)
  invisible(NULL)
}

main()
