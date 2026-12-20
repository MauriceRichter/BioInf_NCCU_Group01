#!/usr/bin/env Rscript

abort <- function(message) {
  stop(message, call. = FALSE)
}

parse_arguments <- function(args) {
  settings <- list(
    differential_dir = "results/differential",
    counts = "results/counts/ortholog_counts.tsv",
    out_dir = "results/step8",
    figures_dir = "results/figures",
    chemosensory_list = "data/metadata/chemosensory_orthologs.tsv",
    paper_genes = NULL,
    padj_cutoff = 0.05,
    prob_cutoff = 0.95
  )
  if ("--help" %in% args || "-h" %in% args) {
    cat(
      "Usage: Rscript code/s8_interpret_results.R [options]\n\n",
      "Options:\n",
      "  --differential-dir PATH  Step 7 result directory\n",
      "  --counts PATH            Step 6 ortholog count matrix\n",
      "  --out-dir PATH           Step 8 tables and report directory\n",
      "  --figures-dir PATH       Figure output directory\n",
      "  --chemosensory-list PATH TSV with ortholog_id and family\n",
      "                           (Obp/Or/Gr/Ir/CheAB/Csp); default:\n",
      "                           ", settings$chemosensory_list, ".\n",
      "                           Use \"none\" to skip enrichment\n",
      "  --paper-genes PATH       Optional TSV with ortholog_id from paper Table S11\n",
      "  --padj-cutoff NUMBER     DESeq2 adjusted-p threshold (default 0.05)\n",
      "  --prob-cutoff NUMBER     NOISeq probability threshold (default 0.95)\n",
      sep = ""
    )
    return(NULL)
  }

  option_map <- c(
    "--differential-dir" = "differential_dir",
    "--counts" = "counts",
    "--out-dir" = "out_dir",
    "--figures-dir" = "figures_dir",
    "--chemosensory-list" = "chemosensory_list",
    "--paper-genes" = "paper_genes",
    "--padj-cutoff" = "padj_cutoff",
    "--prob-cutoff" = "prob_cutoff"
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
    if (key %in% c("padj_cutoff", "prob_cutoff")) {
      value <- suppressWarnings(as.numeric(value))
      if (length(value) != 1L || is.na(value) || value <= 0 || value >= 1) {
        abort(paste(option, "must be a number strictly between 0 and 1."))
      }
    }
    settings[[key]] <- value
    index <- index + 2L
  }
  if (identical(tolower(settings$chemosensory_list), "none")) {
    settings["chemosensory_list"] <- list(NULL)
  }
  settings
}

read_table <- function(path) {
  if (!file.exists(path)) {
    abort(paste("Required input file does not exist:", path))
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

find_column <- function(table, candidates, description, required = TRUE) {
  normalized_names <- tolower(gsub("[^[:alnum:]]", "", names(table)))
  normalized_candidates <- tolower(gsub("[^[:alnum:]]", "", candidates))
  index <- match(normalized_candidates, normalized_names)
  index <- index[!is.na(index)]
  if (length(index) == 0L) {
    if (required) {
      abort(paste(
        "Input table is missing", description, "column; expected one of:",
        paste(candidates, collapse = ", ")
      ))
    }
    return(NULL)
  }
  names(table)[index[[1L]]]
}

validate_ids <- function(table, path) {
  id_column <- find_column(table, "ortholog_id", "ortholog ID")
  ids <- trimws(as.character(table[[id_column]]))
  if (anyNA(ids) || any(ids == "")) {
    abort(paste(path, "contains an empty ortholog ID."))
  }
  if (anyDuplicated(ids)) {
    abort(paste(path, "contains duplicate ortholog IDs."))
  }
  table$ortholog_id <- ids
  if (id_column != "ortholog_id") {
    table[[id_column]] <- NULL
  }
  table
}

read_result_entry <- function(spec, differential_dir, universe) {
  path <- file.path(differential_dir, spec$filename)
  table <- validate_ids(read_table(path), path)
  unknown_ids <- setdiff(table$ortholog_id, universe)
  if (length(unknown_ids) > 0L) {
    abort(paste(
      basename(path), "contains ortholog IDs absent from the Step 6 matrix:",
      paste(utils::head(unknown_ids, 5L), collapse = ", ")
    ))
  }

  if (spec$method == "NOISeq") {
    table$.prob <- suppressWarnings(as.numeric(
      table[[find_column(table, c("prob", "probability"), "NOISeq probability")]]
    ))
    table$.effect <- suppressWarnings(as.numeric(
      table[[find_column(table, c("M", "log2FoldChange"), "NOISeq M/effect")]]
    ))
    table$.plot_y <- suppressWarnings(as.numeric(
      table[[find_column(table, "D", "NOISeq D statistic")]]
    ))
  } else {
    table$.padj <- suppressWarnings(as.numeric(
      table[[find_column(table, "padj", "DESeq2 adjusted p-value")]]
    ))
    table$.effect <- suppressWarnings(as.numeric(
      table[[find_column(table, "log2FoldChange", "DESeq2 log2 fold change")]]
    ))
  }
  list(
    method = spec$method,
    comparison = spec$comparison,
    sex = spec$sex,
    filename = spec$filename,
    table = table
  )
}

is_significant <- function(entry, settings) {
  if (entry$method == "NOISeq") {
    !is.na(entry$table$.prob) & entry$table$.prob >= settings$prob_cutoff
  } else {
    !is.na(entry$table$.padj) & entry$table$.padj < settings$padj_cutoff
  }
}

directional_ids <- function(entry, settings, direction) {
  significant <- is_significant(entry, settings)
  positive <- !is.na(entry$table$.effect) & entry$table$.effect > 0
  negative <- !is.na(entry$table$.effect) & entry$table$.effect < 0
  keep <- if (direction == "up") {
    significant & positive
  } else {
    significant & negative
  }
  entry$table$ortholog_id[keep]
}

summarize_entry <- function(entry, settings) {
  metric <- if (entry$method == "NOISeq") {
    entry$table$.prob
  } else {
    entry$table$.padj
  }
  up <- directional_ids(entry, settings, "up")
  down <- directional_ids(entry, settings, "down")
  data.frame(
    method = entry$method,
    comparison = entry$comparison,
    sex = entry$sex,
    n_tested = sum(!is.na(metric) & is.finite(metric)),
    significant = length(up) + length(down),
    up_in_test_group = length(up),
    down_in_test_group = length(down),
    threshold = if (entry$method == "NOISeq") {
      paste0("prob >= ", settings$prob_cutoff)
    } else {
      paste0("padj < ", settings$padj_cutoff)
    },
    stringsAsFactors = FALSE
  )
}

write_tsv <- function(table, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.table(
    table,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = "NA"
  )
}

save_plot <- function(path_without_extension, draw, width, height) {
  dir.create(dirname(path_without_extension), recursive = TRUE, showWarnings = FALSE)
  pdf_path <- paste0(path_without_extension, ".pdf")
  grDevices::pdf(pdf_path, width = width, height = height, useDingbats = FALSE)
  tryCatch(draw(), finally = grDevices::dev.off())

  png_path <- paste0(path_without_extension, ".png")
  grDevices::png(png_path, width = width, height = height, units = "in", res = 180)
  tryCatch(draw(), finally = grDevices::dev.off())
  message("Wrote ", pdf_path, " and ", png_path)
}

plot_significant_counts <- function(summary_table, path) {
  labels <- vapply(seq_len(nrow(summary_table)), function(index) {
    paste(
      summary_table$method[[index]],
      gsub("_vs_", "\nvs\n", summary_table$comparison[[index]]),
      summary_table$sex[[index]],
      sep = "\n"
    )
  }, character(1))
  values <- rbind(
    Up = summary_table$up_in_test_group,
    Down = summary_table$down_in_test_group
  )
  colnames(values) <- labels
  save_plot(path, function() {
    graphics::par(mar = c(9, 5, 3, 1))
    graphics::barplot(
      values,
      beside = TRUE,
      col = c("#2878B5", "#D9534F"),
      las = 2,
      cex.names = 0.72,
      ylab = "Significant orthologs",
      main = "Differential-expression results by analysis"
    )
    graphics::legend(
      "topright",
      legend = rownames(values),
      fill = c("#2878B5", "#D9534F"),
      bty = "n"
    )
    graphics::mtext(
      "NOISeq: probability >= selected cutoff; DESeq2: adjusted p < selected cutoff.",
      side = 1,
      line = 7.5,
      cex = 0.72
    )
  }, width = 13, height = 8)
}

plot_noi_md <- function(entries, settings, path) {
  noi_entries <- Filter(function(entry) entry$method == "NOISeq", entries)
  n_rows <- length(noi_entries) / 2
  save_plot(path, function() {
    old_par <- graphics::par(mfrow = c(n_rows, 2), mar = c(4, 4, 3, 1))
    on.exit(graphics::par(old_par), add = TRUE)
    for (entry in noi_entries) {
      table <- entry$table
      valid <- is.finite(table$.effect) & is.finite(table$.plot_y)
      selected <- valid & is_significant(entry, settings)
      title <- paste(
        gsub("_vs_", " vs ", entry$comparison),
        entry$sex,
        sep = "\n"
      )
      graphics::plot(
        table$.effect[valid],
        table$.plot_y[valid],
        pch = 16,
        cex = 0.35,
        col = ifelse(selected[valid], "#D9534F88", "#55555555"),
        xlab = "NOISeq M (log2 expression ratio)",
        ylab = "NOISeq D",
        main = title
      )
      graphics::abline(v = 0, col = "grey70", lty = 2)
    }
  }, width = 12, height = 4.5 * n_rows)
}

plot_deseq2_volcano <- function(entries, settings, path) {
  deseq_entries <- Filter(function(entry) entry$method == "DESeq2", entries)
  save_plot(path, function() {
    old_par <- graphics::par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
    on.exit(graphics::par(old_par), add = TRUE)
    for (entry in deseq_entries) {
      table <- entry$table
      valid <- is.finite(table$.effect) & !is.na(table$.padj)
      y <- -log10(pmax(table$.padj[valid], .Machine$double.xmin))
      significant <- table$.padj[valid] < settings$padj_cutoff
      graphics::plot(
        table$.effect[valid],
        y,
        pch = 16,
        cex = 0.4,
        col = ifelse(significant, "#D9534F88", "#55555555"),
        xlab = "DESeq2 log2 fold change (test vs reference)",
        ylab = "-log10(adjusted p-value)",
        main = gsub("_vs_", " vs ", entry$comparison)
      )
      graphics::abline(h = -log10(settings$padj_cutoff), col = "grey40", lty = 2)
      graphics::abline(v = 0, col = "grey70", lty = 2)
    }
  }, width = 12, height = 6)
}

build_noi_overlap <- function(entries, settings) {
  comparisons <- unique(vapply(
    Filter(function(entry) entry$method == "NOISeq", entries),
    `[[`,
    character(1),
    "comparison"
  ))
  rows <- list()
  membership_rows <- list()
  for (comparison in comparisons) {
    male <- Filter(function(entry) {
      entry$method == "NOISeq" && entry$comparison == comparison &&
        entry$sex == "male"
    }, entries)[[1L]]
    female <- Filter(function(entry) {
      entry$method == "NOISeq" && entry$comparison == comparison &&
        entry$sex == "female"
    }, entries)[[1L]]
    for (direction in c("up", "down")) {
      male_ids <- directional_ids(male, settings, direction)
      female_ids <- directional_ids(female, settings, direction)
      shared <- intersect(male_ids, female_ids)
      rows[[length(rows) + 1L]] <- data.frame(
        comparison = comparison,
        direction = direction,
        male_only = length(setdiff(male_ids, female_ids)),
        shared = length(shared),
        female_only = length(setdiff(female_ids, male_ids)),
        male_total = length(male_ids),
        female_total = length(female_ids),
        stringsAsFactors = FALSE
      )
      all_ids <- sort(union(male_ids, female_ids))
      if (length(all_ids) > 0L) {
        membership_rows[[length(membership_rows) + 1L]] <- data.frame(
          comparison = comparison,
          direction = direction,
          ortholog_id = all_ids,
          male = all_ids %in% male_ids,
          female = all_ids %in% female_ids,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  list(
    summary = do.call(rbind, rows),
    membership = if (length(membership_rows) > 0L) {
      do.call(rbind, membership_rows)
    } else {
      data.frame(
        comparison = character(),
        direction = character(),
        ortholog_id = character(),
        male = logical(),
        female = logical()
      )
    }
  )
}

plot_noi_venn_analogues <- function(overlap, path) {
  n_rows <- nrow(overlap) / 2
  save_plot(path, function() {
    old_par <- graphics::par(mfrow = c(n_rows, 2), mar = c(1, 1, 3, 1))
    on.exit(graphics::par(old_par), add = TRUE)
    for (index in seq_len(nrow(overlap))) {
      row <- overlap[index, ]
      graphics::plot.new()
      graphics::plot.window(xlim = c(-1.25, 1.25), ylim = c(-1.05, 1.05))
      graphics::symbols(
        x = c(-0.38, 0.38),
        y = c(0, 0),
        circles = c(0.72, 0.72),
        inches = FALSE,
        add = TRUE,
        bg = c(grDevices::adjustcolor("#2878B5", alpha.f = 0.22),
               grDevices::adjustcolor("#D9534F", alpha.f = 0.22)),
        fg = c("#2878B5", "#D9534F"),
        lwd = 2
      )
      graphics::text(-0.53, 0, row$male_only, cex = 1.1)
      graphics::text(0, 0, row$shared, cex = 1.1, font = 2)
      graphics::text(0.53, 0, row$female_only, cex = 1.1)
      graphics::text(-0.43, 0.78, paste0("Male\nn=", row$male_total), cex = 0.75)
      graphics::text(0.43, 0.78, paste0("Female\nn=", row$female_total), cex = 0.75)
      graphics::title(
        main = paste(gsub("_vs_", " vs ", row$comparison), row$direction),
        cex.main = 0.9
      )
    }
  }, width = 10, height = 4 * n_rows)
}

# The paper's host-shift genes: significant in the same direction in Dsec vs Dmel
# and Dsec vs Dsim, in both sexes.
build_four_way <- function(entries, settings, universe) {
  keys <- c(
    Dmel_female = "dsec_taiwan_vs_dmel_taiwan female",
    Dmel_male = "dsec_taiwan_vs_dmel_taiwan male",
    Dsim_female = "dsec_japan_vs_dsim_japan female",
    Dsim_male = "dsec_japan_vs_dsim_japan male"
  )
  entry_keys <- vapply(entries, function(entry) {
    if (entry$method == "NOISeq") paste(entry$comparison, entry$sex) else ""
  }, character(1))
  selected <- entries[match(keys, entry_keys)]
  names(selected) <- names(keys)
  membership <- lapply(c(up = "up", down = "down"), function(direction) {
    sapply(selected, function(entry) {
      universe %in% directional_ids(entry, settings, direction)
    })
  })
  rows <- lapply(names(membership), function(direction) {
    ids <- universe[rowSums(membership[[direction]]) == length(keys)]
    table <- data.frame(
      ortholog_id = ids, direction = rep(direction, length(ids)), stringsAsFactors = FALSE
    )
    for (name in names(selected)) {
      result <- selected[[name]]$table
      index <- match(ids, result$ortholog_id)
      table[[paste0(name, "_M")]] <- result$.effect[index]
      table[[paste0(name, "_prob")]] <- result$.prob[index]
    }
    table
  })
  background <- universe[rowSums(sapply(selected, function(entry) {
    universe %in% entry$table$ortholog_id[is.finite(entry$table$.prob)]
  })) > 0L]
  list(genes = do.call(rbind, rows), membership = membership, background = background)
}

plot_four_way <- function(membership, path) {
  labels <- c("vs Dmel, female", "vs Dmel, male", "vs Dsim, female", "vs Dsim, male")
  colors <- c(up = "#2878B5", down = "#D9534F")
  save_plot(path, function() {
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par), add = TRUE)
    graphics::layout(matrix(1:4, nrow = 2L), heights = c(3, 1.5))
    for (direction in names(membership)) {
      member <- membership[[direction]]
      member <- member[rowSums(member) > 0L, , drop = FALSE]
      pattern <- apply(member, 1L, function(row) paste(as.integer(row), collapse = ""))
      sizes <- sort(table(pattern), decreasing = TRUE)
      all_four <- names(sizes) == "1111"
      x <- seq_along(sizes)
      graphics::par(mar = c(0.5, 9, 4, 1))
      graphics::plot(
        x, sizes, type = "n", axes = FALSE, xlab = "", ylab = "Genes",
        xlim = c(0.5, length(sizes) + 0.5), ylim = c(0, max(sizes) * 1.1),
        main = paste0(
          if (direction == "up") "Higher" else "Lower", " in D. sechellia: ",
          sum(sizes[all_four]), " genes in all four"
        )
      )
      graphics::rect(
        x - 0.35, 0, x + 0.35, sizes, border = NA,
        col = ifelse(all_four, colors[[direction]], "grey70")
      )
      graphics::text(x, sizes, sizes, pos = 3, cex = 0.8)
      graphics::axis(2, las = 1)
      graphics::par(mar = c(1, 9, 0.5, 1))
      graphics::plot(
        x, x, type = "n", axes = FALSE, xlab = "", ylab = "",
        xlim = c(0.5, length(sizes) + 0.5), ylim = c(0.5, 4.5)
      )
      graphics::axis(
        2, at = 4:1, labels = paste0(labels, " (", colSums(member), ")"),
        las = 1, tick = FALSE, cex.axis = 0.85
      )
      for (column in x) {
        present <- strsplit(names(sizes)[[column]], "")[[1L]] == "1"
        graphics::points(
          rep(column, 4L), 4:1, pch = 16, cex = 1.5,
          col = ifelse(present, if (all_four[[column]]) colors[[direction]] else "grey30", "grey90")
        )
      }
    }
  }, width = 14, height = 6.5)
}

# Same layout as Fig. 1 of the paper, with this project's numbers: a four-set Venn
# diagram above the gene families of the genes significant in all four comparisons.
plot_four_way_venn <- function(four_way, annotations, settings, path) {
  sets <- c("Dmel_male", "Dsim_male", "Dmel_female", "Dsim_female")
  set_labels <- c("Dsec/Dmel_M", "Dsec/Dsim_M", "Dsec/Dmel_F", "Dsec/Dsim_F")
  set_colors <- c("#9DB4CC", "#3F6592", "#C9A79C", "#A04A3C")
  label_x <- c(0.10, 0.28, 0.72, 0.90)
  label_y <- c(0.85, 0.93, 0.93, 0.85)
  ellipses <- data.frame(
    x = c(0.35, 0.50, 0.50, 0.65), y = c(0.47, 0.57, 0.57, 0.47), angle = c(135, 135, 45, 45)
  )
  # Centre of each region; names give membership in the order of `sets`.
  regions <- list(
    "1000" = c(0.156, 0.576), "0100" = c(0.348, 0.788),
    "0010" = c(0.652, 0.788), "0001" = c(0.844, 0.576),
    "1100" = c(0.272, 0.692), "0110" = c(0.500, 0.716),
    "0011" = c(0.728, 0.692), "1010" = c(0.296, 0.388),
    "0101" = c(0.704, 0.388), "1001" = c(0.500, 0.252),
    "1110" = c(0.360, 0.572), "0111" = c(0.640, 0.572),
    "1011" = c(0.408, 0.332), "1101" = c(0.592, 0.332),
    "1111" = c(0.500, 0.440)
  )
  families <- c(obp = "Obp", or = "Or", gr = "Gr", ir = "Ir")
  composition <- lapply(c(up = "up", down = "down"), function(direction) {
    ids <- four_way$genes$ortholog_id[four_way$genes$direction == direction]
    family <- annotations$family[match(ids, annotations$ortholog_id)]
    family[!family %in% names(families)] <- "others"
    table(factor(family, levels = c(names(families), "others"), labels = c(families, "Others")))
  })
  bar_limit <- max(unlist(composition), 1) * 1.15

  save_plot(path, function() {
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par), add = TRUE)
    graphics::layout(matrix(1:4, nrow = 2L), heights = c(3, 2))
    for (direction in c("up", "down")) {
      member <- four_way$membership[[direction]][, sets]
      pattern <- apply(member, 1L, function(row) paste(as.integer(row), collapse = ""))
      graphics::par(mar = c(0, 1, 3, 1))
      graphics::plot.new()
      graphics::plot.window(xlim = c(0, 1), ylim = c(0.15, 0.97), asp = 1)
      graphics::title(main = bquote(
        bold(.(if (direction == "up") "A" else "B")) ~ "  Genes" ~
          .(paste0(direction, "-regulated in")) ~ italic("D. sechellia") ~
          "(" * prob >= .(settings$prob_cutoff) * ")"
      ), cex.main = 1.3)
      theta <- seq(0, 2 * pi, length.out = 200L)
      for (index in seq_len(nrow(ellipses))) {
        angle <- ellipses$angle[[index]] * pi / 180
        along <- 0.35 * cos(theta)
        across <- 0.20 * sin(theta)
        graphics::polygon(
          ellipses$x[[index]] + along * cos(angle) - across * sin(angle),
          ellipses$y[[index]] + along * sin(angle) + across * cos(angle),
          col = grDevices::adjustcolor(set_colors[[index]], alpha.f = 0.45),
          border = set_colors[[index]]
        )
      }
      for (name in names(regions)) {
        in_all <- name == "1111"
        graphics::text(
          regions[[name]][[1L]], regions[[name]][[2L]], sum(pattern == name),
          cex = if (in_all) 1.7 else 1.1, font = if (in_all) 2 else 1
        )
      }
      graphics::text(label_x, label_y, set_labels, cex = 1.05)

      counts <- composition[[direction]]
      graphics::par(mar = c(5, 3, 1, 3))
      centers <- graphics::barplot(
        counts, col = "#5B88B8", border = NA, axes = FALSE, space = 1.2,
        ylim = c(0, bar_limit), font.axis = 3, cex.names = 1.1,
        xlab = paste("Composition of the", sum(counts), "genes in all four"), cex.lab = 1.2
      )
      graphics::abline(h = 0, col = "grey60")
      graphics::text(centers, counts, counts, pos = 3, cex = 1.1, xpd = TRUE)
    }
  }, width = 12, height = 8.5)
}

read_optional_gene_list <- function(path, description) {
  if (is.null(path)) {
    return(NULL)
  }
  table <- validate_ids(read_table(path), path)
  if (nrow(table) == 0L) {
    abort(paste(description, "contains no gene IDs:", path))
  }
  table
}

paper_overlap_table <- function(entries, settings, paper_genes) {
  rows <- lapply(entries, function(entry) {
    selected <- unique(c(
      directional_ids(entry, settings, "up"),
      directional_ids(entry, settings, "down")
    ))
    shared <- intersect(selected, paper_genes$ortholog_id)
    data.frame(
      method = entry$method,
      comparison = entry$comparison,
      sex = entry$sex,
      project_significant = length(selected),
      paper_set_size = length(unique(paper_genes$ortholog_id)),
      overlap = length(shared),
      jaccard = if (length(union(selected, paper_genes$ortholog_id)) == 0L) {
        NA_real_
      } else {
        length(shared) / length(union(selected, paper_genes$ortholog_id))
      },
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

read_chemosensory_list <- function(path) {
  if (is.null(path)) {
    return(NULL)
  }
  table <- validate_ids(read_table(path), path)
  family_column <- find_column(table, "family", "chemosensory family")
  table$family <- tolower(trimws(as.character(table[[family_column]])))
  valid_families <- c("obp", "or", "gr", "ir", "cheab", "csp")
  if (anyNA(table$family) || any(!table$family %in% valid_families)) {
    abort(paste(
      "Chemo list family values must be one of:",
      paste(valid_families, collapse = ", ")
    ))
  }
  if (anyDuplicated(table$ortholog_id)) {
    abort("Chemo list must contain at most one row per ortholog_id.")
  }
  table[, c("ortholog_id", "family"), drop = FALSE]
}

# One-sided Fisher exact test: is the category over-represented in the selection?
enrichment_p_value <- function(hits, selected_n, category_n, background_n) {
  if (background_n == 0L || selected_n == 0L || category_n == 0L) {
    return(NA_real_)
  }
  contingency <- matrix(
    c(hits, selected_n - hits,
      category_n - hits, background_n - category_n - selected_n + hits),
    nrow = 2L,
    byrow = TRUE
  )
  stats::fisher.test(contingency, alternative = "greater")$p.value
}

run_enrichment <- function(entries, settings, universe, annotations) {
  categories <- c("all_chemosensory", sort(unique(annotations$family)))
  rows <- list()
  for (entry in entries) {
    significant <- unique(c(
      directional_ids(entry, settings, "up"),
      directional_ids(entry, settings, "down")
    ))
    metric <- if (entry$method == "NOISeq") {
      entry$table$.prob
    } else {
      entry$table$.padj
    }
    tested <- intersect(
      universe,
      entry$table$ortholog_id[!is.na(metric) & is.finite(metric)]
    )
    for (category in categories) {
      category_ids <- if (category == "all_chemosensory") {
        annotations$ortholog_id
      } else {
        annotations$ortholog_id[annotations$family == category]
      }
      category_ids <- intersect(tested, category_ids)
      selected <- intersect(tested, significant)
      overlap <- intersect(selected, category_ids)
      background_n <- length(tested)
      background_category <- length(category_ids)
      selected_n <- length(selected)
      selected_category <- length(overlap)
      p_value <- enrichment_p_value(
        selected_category, selected_n, background_category, background_n
      )
      rows[[length(rows) + 1L]] <- data.frame(
        method = entry$method,
        comparison = entry$comparison,
        sex = entry$sex,
        family = category,
        tested_orthologs = background_n,
        significant_orthologs = selected_n,
        family_in_background = background_category,
        family_in_significant = selected_category,
        p_value = p_value,
        stringsAsFactors = FALSE
      )
    }
  }
  result <- do.call(rbind, rows)
  result$padj_BH <- stats::p.adjust(result$p_value, method = "BH")
  result
}

# Enrichment in the genes significant in all four comparisons, the paper's main
# chemosensory result. Background: genes NOISeq could test in at least one of them.
run_four_way_enrichment <- function(four_way, annotations) {
  background <- four_way$background
  families <- c("all_chemosensory", unique(annotations$family))
  rows <- list()
  for (gene_set in c("up_and_down", "up", "down")) {
    selected <- four_way$genes$ortholog_id[
      gene_set == "up_and_down" | four_way$genes$direction == gene_set
    ]
    result <- do.call(rbind, lapply(families, function(family) {
      ids <- annotations$ortholog_id[
        family == "all_chemosensory" | annotations$family == family
      ]
      ids <- intersect(background, ids)
      hits <- intersect(selected, ids)
      expected <- length(selected) * length(ids) / length(background)
      data.frame(
        gene_set = gene_set,
        family = family,
        background_genes = length(background),
        selected_genes = length(selected),
        family_in_background = length(ids),
        family_in_selected = length(hits),
        expected = round(expected, 3),
        fold = if (expected > 0) round(length(hits) / expected, 2) else NA_real_,
        p_value = enrichment_p_value(
          length(hits), length(selected), length(ids), length(background)
        ),
        genes = paste(sort(hits), collapse = ","),
        stringsAsFactors = FALSE
      )
    }))
    result$padj_BH <- stats::p.adjust(result$p_value, method = "BH")
    rows[[gene_set]] <- result
  }
  table <- do.call(rbind, rows)
  table[, c(setdiff(names(table), "genes"), "genes")]
}

plot_four_way_enrichment <- function(enrichment, path) {
  table <- enrichment[enrichment$gene_set == "up_and_down", , drop = FALSE]
  labels <- c(
    all_chemosensory = "All", obp = "Obp", or = "Or", gr = "Gr", ir = "Ir",
    cheab = "CheA/B", csp = "Csp"
  )[table$family]
  values <- rbind(Observed = table$family_in_selected, Expected = table$expected)
  save_plot(path, function() {
    graphics::par(mar = c(6, 5, 4, 1))
    centers <- graphics::barplot(
      values, beside = TRUE, names.arg = labels, col = c("#5B8E7D", "grey80"),
      border = NA, las = 1, ylim = c(0, max(values) * 1.3), ylab = "Genes",
      main = paste(
        "Chemosensory genes among the", table$selected_genes[[1L]],
        "genes significant in all four comparisons"
      )
    )
    graphics::text(
      colMeans(centers), apply(values, 2L, max),
      sprintf("%.1fx\np = %s", table$fold, vapply(signif(table$p_value, 2), format, character(1))),
      pos = 3, cex = 0.85
    )
    graphics::legend(
      "topright", legend = c("Observed", "Expected by chance"),
      fill = c("#5B8E7D", "grey80"), border = NA, bty = "n"
    )
    graphics::mtext(
      "p: one-sided Fisher exact test, before multiple-testing correction",
      side = 1, line = 4, cex = 0.8
    )
  }, width = 10, height = 6)
}

plot_enrichment <- function(enrichment, path) {
  selected <- enrichment[enrichment$family == "all_chemosensory", , drop = FALSE]
  labels <- vapply(seq_len(nrow(selected)), function(index) {
    paste(
      selected$method[[index]],
      gsub("_vs_", "\nvs\n", selected$comparison[[index]]),
      selected$sex[[index]],
      sep = "\n"
    )
  }, character(1))
  values <- -log10(pmax(selected$padj_BH, .Machine$double.xmin))
  values[is.na(selected$padj_BH)] <- 0
  save_plot(path, function() {
    graphics::par(mar = c(9, 5, 3, 1))
    graphics::barplot(
      values,
      names.arg = labels,
      las = 2,
      cex.names = 0.68,
      col = "#5B8E7D",
      ylab = "-log10(BH-adjusted Fisher p-value)",
      main = "Chemosensory-gene over-representation"
    )
    graphics::abline(h = -log10(0.05), col = "#D9534F", lty = 2)
    graphics::mtext("Dashed line: adjusted p = 0.05", side = 1, line = 7.5, cex = 0.72)
  }, width = 13, height = 8)
}

main <- function() {
  settings <- parse_arguments(commandArgs(trailingOnly = TRUE))
  if (is.null(settings)) {
    return(invisible(NULL))
  }

  count_table <- validate_ids(read_table(settings$counts), settings$counts)
  universe <- count_table$ortholog_id
  specs <- data.frame(
    method = c(
      rep("NOISeq", 4L),
      rep("DESeq2", 2L)
    ),
    comparison = c(
      "dsec_japan_vs_dsim_japan",
      "dsec_japan_vs_dsim_japan",
      "dsec_taiwan_vs_dsec_japan",
      "dsec_taiwan_vs_dsec_japan",
      "dsec_japan_vs_dsim_japan",
      "dsec_taiwan_vs_dsec_japan"
    ),
    sex = c("female", "male", "female", "male", "combined", "combined"),
    filename = c(
      "NOISeq_dsec_japan_vs_dsim_japan_female.tsv",
      "NOISeq_dsec_japan_vs_dsim_japan_male.tsv",
      "NOISeq_dsec_taiwan_vs_dsec_japan_female.tsv",
      "NOISeq_dsec_taiwan_vs_dsec_japan_male.tsv",
      "DESeq2_dsec_japan_vs_dsim_japan.tsv",
      "DESeq2_dsec_taiwan_vs_dsec_japan.tsv"
    ),
    stringsAsFactors = FALSE
  )
  # Step 7 adds Dsec vs Dmel only when the count matrix has Dmel columns.
  dmel_files <- paste0("NOISeq_dsec_taiwan_vs_dmel_taiwan_", c("female", "male"), ".tsv")
  has_dmel <- any(file.exists(file.path(settings$differential_dir, dmel_files)))
  if (has_dmel) {
    specs <- rbind(
      data.frame(
        method = "NOISeq",
        comparison = "dsec_taiwan_vs_dmel_taiwan",
        sex = c("female", "male"),
        filename = dmel_files,
        stringsAsFactors = FALSE
      ),
      specs
    )
  }
  # Step 7 can be run with NOISeq only.
  has_deseq2 <- any(file.exists(
    file.path(settings$differential_dir, specs$filename[specs$method == "DESeq2"])
  ))
  if (!has_deseq2) {
    message("No DESeq2 results in ", settings$differential_dir, "; using NOISeq only.")
    specs <- specs[specs$method == "NOISeq", , drop = FALSE]
  }
  entries <- lapply(seq_len(nrow(specs)), function(index) {
    read_result_entry(specs[index, ], settings$differential_dir, universe)
  })

  dir.create(settings$out_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(settings$figures_dir, recursive = TRUE, showWarnings = FALSE)
  summary_table <- do.call(rbind, lapply(entries, summarize_entry, settings = settings))
  write_tsv(summary_table, file.path(settings$out_dir, "step8_de_summary.tsv"))
  plot_significant_counts(
    summary_table,
    file.path(settings$figures_dir, "step8_significant_counts")
  )

  overlap <- build_noi_overlap(entries, settings)
  write_tsv(overlap$summary, file.path(settings$out_dir, "step8_noi_sex_overlap.tsv"))
  write_tsv(overlap$membership, file.path(settings$out_dir, "step8_noi_gene_membership.tsv"))
  plot_noi_venn_analogues(
    overlap$summary,
    file.path(settings$figures_dir, "step8_noi_sex_overlap")
  )
  plot_noi_md(entries, settings, file.path(settings$figures_dir, "step8_noi_md"))
  if (has_dmel) {
    four_way <- build_four_way(entries, settings, universe)
    write_tsv(four_way$genes, file.path(settings$out_dir, "step8_four_way_genes.tsv"))
    plot_four_way(
      four_way$membership, file.path(settings$figures_dir, "step8_four_way_overlap")
    )
  }
  if (has_deseq2) {
    plot_deseq2_volcano(
      entries,
      settings,
      file.path(settings$figures_dir, "step8_deseq2_volcano")
    )
  }

  paper_benchmark <- data.frame(
    source = "Shiao et al. 2015, Fig. 1 / Table S11",
    upregulated = 147L,
    downregulated = 84L,
    total = 231L,
    definition = "Intersection across four species-by-sex comparisons; NOISeq probability >= 0.95",
    stringsAsFactors = FALSE
  )
  write_tsv(paper_benchmark, file.path(settings$out_dir, "paper_benchmark.tsv"))

  paper_genes <- read_optional_gene_list(settings$paper_genes, "Paper gene list")
  report_lines <- c(
    "Step 8 interpretation summary",
    "",
    paste0("Step 6 ortholog universe: ", length(universe), " orthologs."),
    paste0("NOISeq cutoff: probability >= ", settings$prob_cutoff,
           " (sex-stratified exploratory calls)."),
    if (has_deseq2) {
      paste0("DESeq2 cutoff: adjusted p-value < ", settings$padj_cutoff, ".")
    } else {
      "DESeq2: no results in the Step 7 directory, so not included."
    },
    paste0("Step 7 results read from: ", settings$differential_dir, "."),
    "",
    "Paper benchmark: 147 upregulated + 84 downregulated = 231 genes.",
    "The paper's 231-gene set is an intersection across four species-by-sex",
    "contrasts (Dsec vs Dmel and Dsec vs Dsim), using FPKM and NOISeq.",
    if (has_dmel) {
      c(
        paste0(
          "This project, same four contrasts: ",
          sum(four_way$genes$direction == "up"), " upregulated + ",
          sum(four_way$genes$direction == "down"), " downregulated = ",
          nrow(four_way$genes), " genes"
        ),
        "(step8_four_way_genes.tsv). It uses featureCounts counts, and Dmel lanes are",
        "simulated because only one lane per sex exists."
      )
    } else {
      c(
        "This project currently tests Dsec Japan vs Dsim Japan and Dsec Taiwan vs",
        "Dsec Japan using featureCounts counts. These totals are not a like-for-like",
        "replication; use a supplied paper gene list for direct ID overlap."
      )
    }
  )
  if (is.null(paper_genes)) {
    report_lines <- c(
      report_lines,
      "",
      "No --paper-genes list supplied; only the published 231-gene benchmark is reported."
    )
  } else {
    paper_overlap <- paper_overlap_table(entries, settings, paper_genes)
    write_tsv(paper_overlap, file.path(settings$out_dir, "step8_paper_gene_overlap.tsv"))
    report_lines <- c(
      report_lines,
      "",
      paste0(
        "Compared against ", length(unique(paper_genes$ortholog_id)),
        " ortholog IDs supplied with --paper-genes."
      )
    )
  }

  annotations <- read_chemosensory_list(settings$chemosensory_list)
  if (is.null(annotations)) {
    report_lines <- c(
      report_lines,
      "",
      "Chemosensory enrichment was NOT run: provide --chemosensory-list with",
      "ortholog_id and family columns (Obp, Or, Gr, Ir, CheAB or Csp)."
    )
    message(
      "Chemosensory enrichment skipped: pass --chemosensory-list with ",
      "ortholog_id and family columns to run it."
    )
  } else {
    enrichment <- run_enrichment(entries, settings, universe, annotations)
    write_tsv(enrichment, file.path(settings$out_dir, "step8_chemosensory_enrichment.tsv"))
    plot_enrichment(
      enrichment,
      file.path(settings$figures_dir, "step8_chemosensory_enrichment")
    )
    report_lines <- c(
      report_lines,
      "",
      paste0(
        "Chemosensory enrichment used ", nrow(annotations),
        " annotated orthologs in the supplied list; Fisher's exact test with",
        " BH adjustment across all method/comparison/family tests."
      )
    )
  }

  if (has_dmel && !is.null(annotations)) {
    plot_four_way_venn(
      four_way, annotations, settings,
      file.path(settings$figures_dir, "step8_four_way_venn")
    )
    four_way_enrichment <- run_four_way_enrichment(four_way, annotations)
    write_tsv(
      four_way_enrichment,
      file.path(settings$out_dir, "step8_four_way_enrichment.tsv")
    )
    plot_four_way_enrichment(
      four_way_enrichment,
      file.path(settings$figures_dir, "step8_four_way_enrichment")
    )
    total <- four_way_enrichment[1L, ]
    report_lines <- c(
      report_lines,
      "",
      paste0(
        "Genes significant in all four contrasts: ", total$family_in_selected, " of ",
        total$selected_genes, " are chemosensory (", total$fold,
        "x expected, Fisher p = ", signif(total$p_value, 2), ")."
      ),
      "The paper reports 18 of 231, from 177 of 9,844 expressed genes (4.3x expected)."
    )
  }

  writeLines(report_lines, file.path(settings$out_dir, "step8_report.txt"))
  writeLines(
    capture.output(sessionInfo()),
    file.path(settings$out_dir, "step8_sessionInfo.txt")
  )
  message("Wrote Step 8 tables and report under ", settings$out_dir)
  invisible(NULL)
}

main()
