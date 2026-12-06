#!/usr/bin/env Rscript

parse_args <- function(args) {
  options <- list(
    input = NULL, background = NULL, config = NULL,
    output = "methionine_pathway_expression_overlay_v6_R.svg", assignments = NULL,
    "input-format" = "auto", "gene-col" = NULL, "symbol-col" = NULL, "fc-col" = NULL,
    "p-col" = NULL, "ec-col" = NULL, "step-col" = NULL, "p-cutoff" = "0.05",
    "fc-limit" = "2", "box-style" = "separate", "strict-reaction-genes" = "true"
  )
  if (any(args %in% c("--help", "-h"))) {
    cat(
      "Usage: Rscript overlay_pathway_expression_v6.R --input results.csv [options]\n",
      "  --input-format auto|results|assignments  (auto detects the Python assignment columns)\n",
      "  --output FILE       SVG output (default: methionine_pathway_expression_overlay_v6_R.svg)\n",
      "  --assignments FILE  Output assignments CSV (default: <output stem>_assignments.csv)\n",
      "  --background FILE   Override the embedded v6 SVG background\n",
      "  --config FILE       Override the embedded JSON reaction rules and box anchors\n",
      "  --gene-col NAME --symbol-col NAME --fc-col NAME --p-col NAME --ec-col NAME --step-col NAME\n",
      "  --p-cutoff NUMBER   Adjusted p-value cutoff, default 0.05 (prefers padj)\n",
      "  --fc-limit NUMBER   Symmetric log2 fold-change color limit, default 2\n",
      "  --box-style separate|binned   Labeled gene boxes or one fixed-size box per reaction\n",
      "  --strict-reaction-genes true|false   Apply curated filters to raw results (default true)\n",
      sep = ""
    )
    quit(status = 0L)
  }
  if (length(args) %% 2L != 0L) stop("Options must use --name value pairs.", call. = FALSE)
  for (i in seq_len(length(args) / 2L) * 2L - 1L) {
    key <- sub("^--", "", args[i])
    if (!startsWith(args[i], "--") || !key %in% names(options) || startsWith(args[i + 1L], "--")) {
      stop("Invalid option or missing value: ", args[i], call. = FALSE)
    }
    options[[key]] <- args[i + 1L]
  }
  if (is.null(options$input)) stop("--input is required. See --help.", call. = FALSE)
  if (!options[["input-format"]] %in% c("auto", "results", "assignments")) {
    stop("--input-format must be auto, results, or assignments.", call. = FALSE)
  }
  if (!options[["box-style"]] %in% c("separate", "binned")) {
    stop("--box-style must be separate or binned.", call. = FALSE)
  }
  for (key in c("p-cutoff", "fc-limit")) {
    options[[key]] <- suppressWarnings(as.numeric(options[[key]]))
    if (!is.finite(options[[key]])) stop("--", key, " must be finite.", call. = FALSE)
  }
  if (options[["p-cutoff"]] < 0 || options[["p-cutoff"]] > 1) {
    stop("--p-cutoff must be between 0 and 1.", call. = FALSE)
  }
  if (options[["fc-limit"]] <= 0) stop("--fc-limit must be positive.", call. = FALSE)
  strict <- tolower(options[["strict-reaction-genes"]])
  if (!strict %in% c("true", "false")) {
    stop("--strict-reaction-genes must be true or false.", call. = FALSE)
  }
  options[["strict-reaction-genes"]] <- strict == "true"
  options
}

read_results <- function(path) {
  if (!file.exists(path)) stop("Input file does not exist: ", path, call. = FALSE)
  header <- readLines(path, n = 1L, warn = FALSE)
  if (!length(header)) stop("Input table is empty.", call. = FALSE)
  sep <- if (grepl("\t", header, fixed = TRUE)) "\t" else ","
  utils::read.table(
    path, header = TRUE, sep = sep, quote = "\"", comment.char = "",
    check.names = FALSE, colClasses = "character", fill = TRUE,
    na.strings = c("", "NA", "NaN", "nan"), fileEncoding = "UTF-8-BOM"
  )
}

normalize_overlay_input <- function(data) {
  data <- as.data.frame(data)
  data[] <- lapply(data, function(column) {
    column <- as.character(column)
    column[is.na(column)] <- ""
    trimws(column, whitespace = "[\\h\\v]")
  })
  data
}

pick_column <- function(data, requested, candidates, required = TRUE) {
  if (!is.null(requested)) {
    if (!requested %in% names(data)) stop("Missing requested column: ", requested, call. = FALSE)
    return(requested)
  }
  hits <- intersect(candidates, names(data))
  if (length(hits)) return(hits[1L])
  if (required) stop("Missing a column from: ", paste(candidates, collapse = ", "), call. = FALSE)
  NULL
}

gene_locus <- function(value) sub("\\.[0-9]+$", "", toupper(value))

symbol_label <- function(values) {
  for (value in values) {
    parts <- strsplit(value, "[\\s,;|/]+", perl = TRUE)[[1L]]
    parts <- parts[nzchar(parts) & !grepl(
      "^(AT[1-5CM]G\\d{5}|[A-Z]\\d+[A-Z]\\d+(?:\\.\\d+)+)$",
      parts, ignore.case = TRUE, perl = TRUE
    )]
    if (length(parts)) return(parts[1L])
  }
  ""
}

normalize_alias <- function(value) {
  value <- chartr("\u03b2\u03b3", "\u0392\u0393", toupper(value))
  value <- gsub("\u0392", "BETA", value, fixed = TRUE)
  value <- gsub("\u0393", "GAMMA", value, fixed = TRUE)
  trimws(gsub("[\\s_/-]+", " ", value, perl = TRUE))
}

build_assignments <- function(data, options, config) {
  columns <- function(key, candidates, required = TRUE) {
    pick_column(data, options[[key]], candidates, required)
  }
  gene_col <- columns("gene-col", config$gene_col_candidates)
  fc_col <- columns("fc-col", config$fc_col_candidates)
  p_col <- columns("p-col", unique(c("padj", config$p_col_candidates)))
  step_col <- columns("step-col", config$step_col_candidates, FALSE)
  ec_col <- columns("ec-col", config$ec_col_candidates, FALSE)
  symbol_col <- columns("symbol-col", config$symbol_col_candidates, FALSE)
  message("Using ", p_col, " <= ", options[["p-cutoff"]], " for significance.")

  fc <- suppressWarnings(as.numeric(data[[fc_col]]))
  pv <- suppressWarnings(as.numeric(data[[p_col]]))
  genes <- data[[gene_col]]
  loci <- gene_locus(genes)
  curated <- config$curated_gene_ids
  membership <- split(rep(names(curated), lengths(curated)), unlist(curated, use.names = FALSE))
  unique_steps <- vapply(membership, function(x) if (length(x) == 1L) x else "", "")
  # A locus with several aliases can still be placed if they share one map anchor.
  shared_anchor_steps <- vapply(membership, function(steps) {
    first <- config$layout[[steps[1L]]]
    same_anchor <- vapply(steps[-1L], function(step) identical(config$layout[[step]], first), FALSE)
    if (length(steps) > 1L && !is.null(first) && all(same_anchor)) steps[1L] else ""
  }, "")
  aliases <- unlist(config$step_aliases)
  alias_keys <- normalize_alias(names(aliases))
  priority <- order(nchar(gsub(" ", "", alias_keys)), alias_keys, decreasing = TRUE, method = "radix")
  phrases <- priority[grepl(" ", alias_keys[priority], fixed = TRUE)]
  tokens <- priority[!grepl(" ", alias_keys[priority], fixed = TRUE) & nchar(alias_keys[priority]) <= 3L]
  canonical_step <- function(value) {
    key <- normalize_alias(value)
    exact <- match(c(key, gsub(" ", "", key)), names(aliases), nomatch = 0L)
    if (any(exact > 0L)) return(unname(aliases[exact[exact > 0L][1L]]))
    for (i in phrases) if (grepl(alias_keys[i], key, fixed = TRUE)) return(aliases[[i]])
    hits <- tokens[alias_keys[tokens] %in% strsplit(key, "[^A-Z0-9]+")[[1L]]]
    if (length(hits)) aliases[[hits[1L]]] else ""
  }

  available <- function(cols) intersect(cols, names(data))
  filter_cols <- available(config$filter_col_candidates)
  symbol_cols <- available(c(symbol_col, config$symbol_col_candidates))
  text_cols <- available(config$text_col_candidates)
  alias_cols <- available(c(step_col, config$step_col_candidates, config$symbol_col_candidates,
                            "Protein.names", "description", "short_description"))
  identity_cols <- available(c(gene_col, symbol_col, "Symbol", "symbol", "gene", "gene_symbol",
                               "gene_name", "gene_synonym", "Gene.Names", "Protein.names",
                               "protein_name", "description", "short_description"))
  has_match <- function(patterns, values) {
    any(vapply(patterns, function(pattern) any(grepl(pattern, values, perl = TRUE, ignore.case = TRUE)), FALSE))
  }
  join_values <- function(row, cols) {
    values <- row[cols]
    toupper(paste(values[nzchar(values)], collapse = " | "))
  }
  candidates <- which(is.finite(fc) & is.finite(pv) & pv <= options[["p-cutoff"]])
  steps <- labels <- character(length(candidates))
  for (j in seq_along(candidates)) {
    i <- candidates[j]
    row <- vapply(data, function(column) column[i], "")
    assay <- row[filter_cols]
    if (any(grepl("metabol|gcms|lcms|lc-ms|ms|mass spec|mass-spec", assay, ignore.case = TRUE)) &&
        !any(grepl("transcript|rnaseq|rna-seq|gene|deg|expression", assay, ignore.case = TRUE))) next

    step <- unname(unique_steps[loci[i]])
    if (is.na(step)) step <- ""
    if (!nzchar(step)) {
      values <- row[alias_cols]
      for (value in values[nzchar(values)]) {
        step <- canonical_step(value)
        if (nzchar(step)) break
      }
    }
    if (!nzchar(step)) {
      description <- join_values(row, text_cols)
      ec <- if (is.null(ec_col)) "" else row[[ec_col]]
      for (name in names(config$match_specs)) {
        spec <- config$match_specs[[name]]
        if (has_match(spec$ec, ec) || has_match(spec$text, description)) {
          step <- name
          break
        }
      }
    }
    if (!nzchar(step) && loci[i] %in% names(shared_anchor_steps)) {
      step <- unname(shared_anchor_steps[loci[i]])
    }
    if (!step %in% names(config$layout)) next

    if (options[["strict-reaction-genes"]] && !loci[i] %in% curated[[step]]) {
      if (step %in% config$curated_only_steps && length(curated[[step]])) next
      ident <- join_values(row, identity_cols)
      if (step == "CBS" && grepl(
        "CBS\\s*DOMAIN|CBSDUF|CBSCLC|CBSCBS|CYSTATHIONINE BETA[- ]SYNTHASE.*FAMILY",
        ident, perl = TRUE
      )) next
      patterns <- config$step_symbol_patterns[[step]]
      if (length(patterns)) {
        parts <- strsplit(ident, "[^A-Z0-9_.-]+")[[1L]]
        if (!has_match(patterns, c(ident, parts[nzchar(parts)]))) next
      } else if (length(curated[[step]])) next
    }
    steps[j] <- step
    label <- symbol_label(row[symbol_cols])
    labels[j] <- if (nzchar(label)) label else loci[i]
  }
  result <- data.frame(step = steps, gene_id = genes[candidates], label = labels,
                       log2FoldChange = fc[candidates], p_value = pv[candidates])
  result <- result[nzchar(result$step), , drop = FALSE]
  result <- result[order(result$step, result$p_value, gene_locus(result$gene_id), method = "radix"), ]
  key <- data.frame(step = result$step, gene = gene_locus(result$gene_id), label = toupper(result$label))
  result[!duplicated(key), , drop = FALSE]
}

assignment_columns <- c("step", "gene_id", "label", "log2FoldChange", "p_value")

read_assignments <- function(data, config) {
  if (!all(assignment_columns %in% names(data))) {
    stop("Assignment input requires: ", paste(assignment_columns, collapse = ", "), call. = FALSE)
  }
  data <- data[assignment_columns]
  for (key in c("log2FoldChange", "p_value")) {
    data[[key]] <- suppressWarnings(as.numeric(data[[key]]))
    if (any(!is.finite(data[[key]]))) stop("Invalid assignment values in ", key, call. = FALSE)
  }
  unknown <- setdiff(data$step, names(config$layout))
  if (length(unknown)) stop("Unknown assignment steps: ", paste(unknown, collapse = ", "), call. = FALSE)
  missing <- !nzchar(data$label)
  data$label[missing] <- gene_locus(data$gene_id[missing])
  data
}

add_svg <- function(parent, tag, ..., label = NULL) {
  attrs <- list(...)
  attrs <- lapply(attrs, function(value) {
    if (is.numeric(value)) format(value, scientific = FALSE, trim = TRUE, digits = 14) else value
  })
  do.call(xml2::xml_add_child, c(list(parent, tag), if (!is.null(label)) list(label), attrs))
}

fc_color <- function(value, limit, colors) {
  t <- (max(-limit, min(limit, value)) + limit) / (2 * limit)
  neutral <- colors[, 2L]
  if (t <= 0.5) {
    start <- colors[, 1L]
    channels <- start + (neutral - start) * (2 * t)
  } else {
    channels <- neutral + (colors[, 3L] - neutral) * ((t - 0.5) / 0.5)
  }
  paste0("#", paste(sprintf("%02X", as.integer(round(channels))), collapse = ""))
}

label_color <- function(fill) {
  rgb <- grDevices::col2rgb(fill)[, 1L] / 255
  linear <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  if (sum(linear * c(0.2126, 0.7152, 0.0722)) < 0.179) "#FFFFFF" else "#000000"
}

fit_label <- function(label, width, height) {
  max_font <- min(22, height * 0.64)
  size <- min(max_font, (width - 6) / max(nchar(label) * 0.56, 1))
  if (size >= 5.5 || nchar(label) < 2L) return(list(lines = label, size = size))
  # Keep separators and retain the entire label when it needs two lines.
  breaks <- gregexpr("[/_-](?=.)", label, perl = TRUE)[[1L]]
  split <- if (breaks[1L] < 0L) floor(nchar(label) / 2) else breaks[which.min(abs(breaks - nchar(label) / 2))]
  lines <- c(substr(label, 1L, split), substr(label, split + 1L, nchar(label)))
  size <- min(max_font * 0.88, (width - 6) / (max(nchar(lines)) * 0.56), (height - 4) / 2.1)
  list(lines = lines, size = size)
}

draw_binned_box <- function(group, rows, x, y, cell, limit, colors) {
  n <- nrow(rows)
  bin_width <- cell$width / n
  for (i in seq_len(n)) {
    bin <- add_svg(group, "rect", x = x + (i - 1L) * bin_width, y = y,
                   width = bin_width, height = cell$height, fill = fc_color(rows$log2FoldChange[i], limit, colors),
                   "data-gene-id" = rows$gene_id[i])
    name <- if (rows$label[i] == rows$gene_id[i]) rows$label[i] else {
      paste0(rows$label[i], " (", rows$gene_id[i], ")")
    }
    add_svg(bin, "title", label = sprintf("%s\nlog2 fold change: %.4g\nInput p-value: %.4g",
                                         name, rows$log2FoldChange[i], rows$p_value[i]))
  }
  if (n > 1L) {
    dividers <- sprintf("M%.8f %.8fv%.8f", x + seq_len(n - 1L) * bin_width, y, cell$height)
    add_svg(group, "path", d = paste(dividers, collapse = " "), fill = "none",
            stroke = "#000000", "stroke-opacity" = 0.85, "stroke-width" = 1.15,
            "pointer-events" = "none")
  }
  add_svg(group, "rect", x = x, y = y, width = cell$width, height = cell$height,
          "data-role" = "bin-outline",
          fill = "none", stroke = "#000000", "stroke-opacity" = 0.85, "stroke-width" = 1.15,
          "pointer-events" = "none")
}

draw_boxes <- function(root, assignments, config, limit, colors, style = "separate") {
  overlay <- add_svg(root, "g", id = "expression_overlay", "font-family" = "Times New Roman, Times, serif")
  boxes <- add_svg(overlay, "g", id = "deg_boxes")
  cell <- config$boxes
  for (step in unique(assignments$step)) {
    rows <- assignments[assignments$step == step, ]
    rows <- rows[order(rows$p_value, -abs(rows$log2FoldChange), gene_locus(rows$gene_id), method = "radix"), ]
    n <- nrow(rows)
    anchor <- config$layout[[step]]
    cols <- if (n <= 3L) n else if (n <= 6L) 3L else if (n <= 10L) 4L else if (n <= 15L) 5L else 6L
    if (!is.null(anchor$max_cols)) cols <- min(cols, anchor$max_cols)
    # Anchor binned reactions as one cell, regardless of their gene count.
    if (style == "binned") cols <- 1L
    height_cells <- if (style == "binned") 1L else ceiling(n / cols)
    width <- cols * cell$width + (cols - 1L) * cell$gap + 2 * cell$pad
    height <- height_cells * cell$height + (height_cells - 1L) * cell$gap + 2 * cell$pad
    x <- anchor$x - switch(anchor$horizontal, center = (width - anchor$width) / 2,
                           right = width - anchor$width, 0)
    if (height_cells > 1L && !is.null(anchor$multirow_min_x)) x <- max(x, anchor$multirow_min_x)
    y <- anchor$y - switch(anchor$vertical, middle = (height - anchor$height) / 2,
                           bottom = height - anchor$height, 0)
    group <- add_svg(boxes, "g", "data-step" = step)
    if (style == "binned") {
      position <- if (is.null(anchor$binned)) c(x, y) + cell$pad else anchor$binned
      draw_binned_box(group, rows, position[1L], position[2L], cell, limit, colors)
      next
    }
    for (i in seq_len(n)) {
      bx <- x + cell$pad + ((i - 1L) %% cols) * (cell$width + cell$gap)
      by <- y + cell$pad + ((i - 1L) %/% cols) * (cell$height + cell$gap)
      fill <- fc_color(rows$log2FoldChange[i], limit, colors)
      gene <- add_svg(group, "g", "data-gene-id" = rows$gene_id[i])
      add_svg(gene, "rect", x = bx, y = by, width = cell$width, height = cell$height,
              rx = 3, ry = 3, fill = fill, stroke = "#000000", "stroke-opacity" = 0.5, "stroke-width" = 1.15)
      label <- rows$label[i]
      if (!nzchar(label)) next
      fitted <- fit_label(label, cell$width, cell$height)
      tx <- bx + cell$width / 2
      line_gap <- fitted$size * 1.05
      ty <- by + cell$height / 2 - line_gap * (length(fitted$lines) - 1L) / 2 + fitted$size * 0.35
      text <- add_svg(gene, "text", x = tx, y = ty, "font-size" = fitted$size,
                      "font-weight" = 700, "text-anchor" = "middle", fill = label_color(fill))
      for (j in seq_along(fitted$lines)) {
        add_svg(text, "tspan", x = tx, dy = if (j == 1L) 0 else line_gap, label = fitted$lines[j])
      }
    }
  }
}

draw_legend <- function(placeholder, limit, colors) {
  xml2::xml_set_text(placeholder, "")
  legend <- add_svg(placeholder, "g", "font-family" = "Times New Roman, Times, serif",
                    fill = "#191919", "text-anchor" = "middle")
  defs <- add_svg(legend, "defs")
  gradient <- add_svg(defs, "linearGradient", id = "expression_fc_scale", x1 = "0%", y1 = "0%",
                      x2 = "100%", y2 = "0%", "color-interpolation" = "sRGB")
  for (i in seq_len(3L)) {
    add_svg(gradient, "stop", offset = c("0%", "50%", "100%")[i],
            "stop-color" = fc_color(c(-limit, 0, limit)[i], limit, colors))
  }
  add_svg(legend, "rect", width = 440, height = 190, rx = 8, fill = "#FFFFFF",
          stroke = "#505050", "stroke-width" = 2)
  add_svg(legend, "text", x = 220, y = 57, "font-size" = 43, "font-weight" = 700,
          label = "Log\u2082 fold change")
  add_svg(legend, "rect", x = 60, y = 80, width = 320, height = 39,
          fill = "url(#expression_fc_scale)", stroke = "#505050", "stroke-width" = 1.5)
  add_svg(legend, "path", d = "M60 119v11 M220 119v11 M380 119v11", fill = "none",
          stroke = "#505050", "stroke-width" = 2)
  ticks <- add_svg(legend, "g", "font-size" = 35)
  value <- sprintf("%.6g", limit)
  for (i in seq_len(3L)) {
    add_svg(ticks, "text", x = c(60, 220, 380)[i], y = 164,
            label = c(paste0("\u2212", value), "0", paste0("+", value))[i])
  }
}

prepare_methionine_pathway <- function(data, options = list()) {
  options <- utils::modifyList(
    list("input-format" = "results", "p-cutoff" = 0.05, "strict-reaction-genes" = TRUE),
    options
  )
  config <- if (is.null(options$config)) {
    jsonlite::fromJSON(default_config_json, simplifyVector = TRUE)
  } else {
    jsonlite::read_json(options$config, simplifyVector = TRUE)
  }
  data <- normalize_overlay_input(data)
  mode <- options[["input-format"]]
  if (mode == "auto") mode <- if (all(assignment_columns %in% names(data))) "assignments" else "results"
  assignments <- if (mode == "assignments") read_assignments(data, config) else build_assignments(data, options, config)
  list(assignments = assignments, config = config, mode = mode)
}

render_methionine_pathway_svg <- function(pathway, limit = 2, style = "separate", background = NULL,
                                          color_down = "#102BFF", color_up = "#FF301A") {
  if (length(limit) != 1L || !is.finite(limit) || limit <= 0) {
    stop("Max |log2FC| must be greater than zero.", call. = FALSE)
  }
  colors <- grDevices::col2rgb(c(color_down, "#F8F8FF", color_up))
  svg <- xml2::read_xml(if (is.null(background)) default_background_svg else background,
                        options = "NONET")
  root <- xml2::xml_root(svg)
  if (xml2::xml_name(root) != "svg") stop("The background must be an SVG.", call. = FALSE)
  xml2::xml_remove(xml2::xml_find_all(root, ".//*[@id='expression_overlay']"))
  legend <- xml2::xml_find_first(root, ".//*[@id='expression_legend']")
  if (inherits(legend, "xml_missing")) stop("SVG is missing the expression_legend group.", call. = FALSE)
  draw_legend(legend, limit, colors)
  draw_boxes(root, pathway$assignments, pathway$config, limit, colors, style)
  svg
}

main <- function() {
  options <- parse_args(commandArgs(TRUE))
  for (package in c("xml2", "jsonlite")) {
    if (!requireNamespace(package, quietly = TRUE)) stop("Install the R package ", package, ".", call. = FALSE)
  }
  pathway <- prepare_methionine_pathway(read_results(options$input), options)
  assignments <- pathway$assignments
  if (!nrow(assignments)) stop("No genes were assigned to pathway steps.", call. = FALSE)
  svg <- render_methionine_pathway_svg(
    pathway, limit = options[["fc-limit"]], style = options[["box-style"]], background = options$background
  )

  csv <- options$assignments
  if (is.null(csv)) csv <- paste0(tools::file_path_sans_ext(options$output), "_assignments.csv")
  outputs <- vapply(c(options$output, csv), function(path) {
    file.path(normalizePath(dirname(path), mustWork = FALSE), basename(path))
  }, "")
  inputs <- normalizePath(c(options$input, options$background, options$config))
  if (anyDuplicated(outputs) || any(outputs %in% inputs)) {
    stop("Use distinct output paths that do not overwrite the inputs.", call. = FALSE)
  }
  for (path in outputs) dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  xml2::write_xml(svg, options$output)
  utils::write.csv(assignments, csv, row.names = FALSE, fileEncoding = "UTF-8")
  message("Wrote SVG: ", options$output, "\nWrote assignments: ", csv,
          "\nPlotted gene assignments: ", nrow(assignments), " (", pathway$mode, " input)")
}

# Built-in defaults for standalone use. Edit these blocks or pass CLI overrides.
default_config_json <- r"---({
  "layout": {
    "GS": {"x": 329.0, "y": 106.0, "width": 125, "height": 50, "horizontal": "left", "vertical": "bottom", "binned": [507, 108]},
    "ASP": {"x": 1152.0, "y": 106.0, "width": 135, "height": 50, "horizontal": "center", "vertical": "bottom"},
    "ASN": {"x": 1893.0, "y": 106.2, "width": 130, "height": 48, "horizontal": "center", "vertical": "top"},
    "AS": {"x": 1895.5, "y": 47.6, "width": 125, "height": 50, "horizontal": "center", "vertical": "bottom"},
    "ASPG": {"x": 1895.5, "y": 199.4, "width": 125, "height": 50, "horizontal": "center", "vertical": "top"},
    "APK": {"x": 304.0, "y": 385.0, "width": 160, "height": 56, "horizontal": "center", "vertical": "bottom"},
    "APS": {"x": 614.0, "y": 334.0, "width": 165, "height": 56, "horizontal": "left", "vertical": "top", "binned": [618, 348]},
    "SAL": {"x": 129.0, "y": 610.0, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "APR": {"x": 614.0, "y": 529.2, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "GLY3": {"x": 240.5, "y": 752.4, "width": 160, "height": 56, "horizontal": "left", "vertical": "top"},
    "SIR": {"x": 614.0, "y": 724.0, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "SERAT": {"x": 63.0, "y": 1213.2, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "OAS": {"x": 748.0, "y": 970.0, "width": 185, "height": 56, "horizontal": "left", "vertical": "bottom", "binned": [746, 1012]},
    "AOS": {"x": 748.0, "y": 921.2, "width": 185, "height": 56, "horizontal": "left", "vertical": "top"},
    "CS26": {"x": 537.0, "y": 1148.8, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "CYSK": {"x": 558.0, "y": 1216.8, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "AK": {"x": 1232.0, "y": 224.0, "width": 235, "height": 82, "horizontal": "right", "vertical": "top", "binned": [1349, 252]},
    "ASDH": {"x": 1530.0, "y": 446.4, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "HK": {"x": 1530.0, "y": 817.2, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "TS": {"x": 2011.5, "y": 862.0, "width": 165, "height": 56, "horizontal": "center", "vertical": "bottom"},
    "CGS": {"x": 1530.0, "y": 1112.4, "width": 170, "height": 56, "horizontal": "left", "vertical": "top"},
    "CGS1": {"x": 1530.0, "y": 1112.4, "width": 170, "height": 56, "horizontal": "left", "vertical": "top"},
    "MTO1": {"x": 1530.0, "y": 1112.4, "width": 170, "height": 56, "horizontal": "left", "vertical": "top"},
    "CBS": {"x": 1249.0, "y": 1352.0, "width": 220, "height": 64, "horizontal": "right", "vertical": "top", "binned": [1351, 1352]},
    "CBL": {"x": 1530.0, "y": 1335.6, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "MS2": {"x": 1530.0, "y": 1580.4, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "SAMS": {"x": 1304.0, "y": 1833.0, "width": 165, "height": 56, "horizontal": "right", "vertical": "top", "binned": [1351, 1865]},
    "SAHH": {"x": 1899.0, "y": 1576.8, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "DHDPS": {"x": 2172.0, "y": 327.6, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "DHDPR": {"x": 2172.0, "y": 385.2, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "HTPR": {"x": 2172.0, "y": 445.0, "width": 150, "height": 52, "horizontal": "left", "vertical": "top", "max_cols": 2},
    "SDH": {"x": 2547.0, "y": 327.6, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "ALDH": {"x": 2547.0, "y": 385.2, "width": 185, "height": 64, "horizontal": "left", "vertical": "top"},
    "LPD": {"x": 2547.0, "y": 594.0, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "OGDH": {"x": 2547.0, "y": 651.6, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "AACT": {"x": 2547.0, "y": 716.4, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "TDH": {"x": 2351.0, "y": 1011.0, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "MGL": {"x": 2216.0, "y": 1641.0, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "CSR": {"x": 2513.0, "y": 1241.0, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "KRI": {"x": 2513.0, "y": 1291.0, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "BCAT": {"x": 2513.0, "y": 1391.0, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "AIP1": {"x": 2513.0, "y": 1191.0, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "DHAD": {"x": 2513.0, "y": 1341.0, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "ARD": {"x": 337.0, "y": 1578.0, "width": 150, "height": 52, "horizontal": "center", "vertical": "top"},
    "TAT": {"x": 998.0, "y": 1572.0, "width": 150, "height": 52, "horizontal": "center", "vertical": "top"},
    "KMTB": {"x": 688.5, "y": 1508.4, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "DHKMP": {"x": 324.0, "y": 1728.0, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "MNT": {"x": 54.0, "y": 2080.8, "width": 240, "height": 70, "horizontal": "left", "vertical": "left"},
    "MTK": {"x": 54.0, "y": 2080.8, "width": 240, "height": 70, "horizontal": "left", "vertical": "bottom"},
    "MTI": {"x": 54.0, "y": 2080.8, "width": 240, "height": 70, "horizontal": "left", "vertical": "bottom"},
    "DEP1": {"x": 54.0, "y": 2080.8, "width": 240, "height": 70, "horizontal": "left", "vertical": "bottom"},
    "SAMDC": {"x": 1041.5, "y": 1989.0, "width": 150, "height": 52, "horizontal": "left", "vertical": "bottom", "binned": [1110, 1993]},
    "SPD": {"x": 541.0, "y": 2161.0, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"},
    "MMT": {"x": 2521.5, "y": 1741.0, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "HMT": {"x": 2308.5, "y": 1857.6, "width": 165, "height": 56, "horizontal": "left", "vertical": "top"},
    "MET": {"x": 1901.0, "y": 1957.0, "width": 165, "height": 56, "horizontal": "left", "vertical": "top", "binned": [1905, 1990]},
    "ACS": {"x": 1513.5, "y": 2187.8, "width": 165, "height": 56, "horizontal": "left", "vertical": "bottom"},
    "ACO": {"x": 1947.5, "y": 2210.8, "width": 165, "height": 56, "horizontal": "center", "vertical": "bottom", "multirow_min_x": 2002.5},
    "EFE": {"x": 1947.5, "y": 2210.8, "width": 165, "height": 56, "horizontal": "center", "vertical": "bottom", "multirow_min_x": 2002.5},
    "MTS": {"x": 2083.5, "y": 1998.0, "width": 150, "height": 52, "horizontal": "left", "vertical": "top"}
  },
  "boxes": {
    "width": 114.0,
    "height": 44.0,
    "pad": 4.0,
    "gap": 4.0
  },
  "step_aliases": {
    "GS": "GS",
    "GLN": "GS",
    "GLN1": "GS",
    "GLN2": "GS",
    "GS1": "GS",
    "GS2": "GS",
    "ASP": "ASP",
    "AAT": "ASP",
    "GOT": "ASP",
    "ASN": "ASN",
    "ASNS": "ASN",
    "AS": "AS",
    "ASPG": "ASPG",
    "ASPGB": "ASPG",
    "ASPARAGINASE": "ASPG",
    "APS": "APS",
    "ATPS": "APS",
    "ATP SULFURYLASE": "APS",
    "APK": "APK",
    "APSK": "APK",
    "ADENYLYLSULFATE KINASE": "APK",
    "APS KINASE": "APK",
    "APR": "APR",
    "APS REDUCTASE": "APR",
    "ADENOSINE 5' PHOSPHOSULFATE REDUCTASE": "APR",
    "SIR": "SIR",
    "SULFITE REDUCTASE": "SIR",
    "SAL": "SAL",
    "GLY3": "GLY3",
    "SERAT": "SERAT",
    "SAT": "SERAT",
    "SERINE ACETYLTRANSFERASE": "SERAT",
    "OAS": "OAS",
    "AOS": "AOS",
    "OASTL": "OAS",
    "OAS-TL": "OAS",
    "CYSTEINE SYNTHASE": "OAS",
    "CS26": "CS26",
    "CYSK": "CYSK",
    "CS": "CS26",
    "AK": "AK",
    "ASPARTOKINASE": "AK",
    "ASDH": "ASDH",
    "ASPARTATE SEMIALDEHYDE DEHYDROGENASE": "ASDH",
    "AKHSDH": "ASDH",
    "HK": "HK",
    "HOMOSERINE KINASE": "HK",
    "TS": "TS",
    "THREONINE SYNTHASE": "TS",
    "CGS": "CGS",
    "CGS1": "CGS1",
    "MTO1": "MTO1",
    "CYSTATHIONINE GAMMA SYNTHASE": "CGS",
    "CBS": "CBS",
    "CYSTATHIONINE BETA SYNTHASE": "CBS",
    "CBL": "CBL",
    "CGL": "CBL",
    "CBL1": "CBL",
    "CYSTATHIONINE BETA LYASE": "CBL",
    "MS": "MS2",
    "MS1": "MS2",
    "MS2": "MS2",
    "METHIONINE SYNTHASE": "MS2",
    "SAMS": "SAMS",
    "MAT": "SAMS",
    "S-ADENOSYLMETHIONINE SYNTHETASE": "SAMS",
    "SAHH": "SAHH",
    "ADENOSYLHOMOCYSTEINASE": "SAHH",
    "DHDPS": "DHDPS",
    "DHDPR": "DHDPR",
    "HTPR": "HTPR",
    "SDH": "SDH",
    "ALDH": "ALDH",
    "LPD": "LPD",
    "OGDH": "OGDH",
    "AACT": "AACT",
    "TDH": "TDH",
    "THREONINE DEHYDRATASE": "TDH",
    "MGL": "MGL",
    "METHIONINE GAMMA LYASE": "MGL",
    "METHIONINASE": "MGL",
    "AIP1": "AIP1",
    "KARI": "AIP1",
    "ILVC": "AIP1",
    "DHAD": "DHAD",
    "ILVD": "DHAD",
    "BCAT": "BCAT",
    "KRI": "KRI",
    "CSR": "CSR",
    "KMTB": "KMTB",
    "KMTB-DIOXYGENASE": "KMTB",
    "TAT": "TAT",
    "DHKMP": "DHKMP",
    "MNT": "MNT",
    "MTK": "MTK",
    "MTI": "MTI",
    "DEP1": "DEP1",
    "SAMDC": "SAMDC",
    "AMD": "SAMDC",
    "ARD": "ARD",
    "SPD": "SPD",
    "SPDS": "SPD",
    "MMT": "MMT",
    "HMT": "HMT",
    "MTS": "MTS",
    "MET": "MET",
    "ACS": "ACS",
    "ACC SYNTHASE": "ACS",
    "ACO": "ACO",
    "EFE": "EFE",
    "ACC OXIDASE": "ACO"
  },
  "match_specs": {
    "GS": {"ec": ["6\\.3\\.1\\.2"], "text": ["\\bGLN1\\b", "\\bGLN2\\b", "GLUTAMINE SYNTHETASE"]},
    "ASP": {"ec": ["2\\.6\\.1\\.1"], "text": ["ASPARTATE AMINOTRANSFERASE", "\\bAAT\\d*\\b", "\\bGOT\\d*\\b"]},
    "ASN": {"ec": ["6\\.3\\.5\\.4"], "text": ["ASPARAGINE SYNTHETASE", "\\bASN\\d*\\b"]},
    "ASPG": {"ec": ["3\\.5\\.1\\.1"], "text": ["ASPARAGINASE", "\\bASPGB\\d*\\b"]},
    "APS": {"ec": ["2\\.7\\.7\\.4"], "text": ["ATP SULFURYLASE", "ADENYLYLSULFATE SYNTHASE"]},
    "APK": {"ec": ["2\\.7\\.1\\.25"], "text": ["ADENYLYLSULFATE KINASE", "APS KINASE"]},
    "APR": {"ec": ["1\\.8\\.4\\.9"], "text": ["APS REDUCTASE", "ADENYLYLSULFATE REDUCTASE", "\\bAPR\\d*\\b"]},
    "SIR": {"ec": ["1\\.8\\.1\\.2"], "text": ["SULFITE REDUCTASE", "\\bSIR\\b"]},
    "SERAT": {"ec": ["2\\.3\\.1\\.30"], "text": ["SERINE ACETYLTRANSFERASE", "\\bSERAT"]},
    "OAS": {"ec": ["2\\.5\\.1\\.47"], "text": ["O-ACETYLSERINE", "OASTL", "CYSTEINE SYNTHASE"]},
    "AK": {"text": ["\\bAK\\b", "ASPARTOKINASE"]},
    "ASDH": {"text": ["ASPARTATE SEMIALDEHYDE DEHYDROGENASE", "AKHSDH", "HOMOSERINE DEHYDROGENASE"]},
    "HK": {"ec": ["2\\.7\\.1\\.39"], "text": ["HOMOSERINE KINASE", "\\bHSK\\b", "\\bHK\\b"]},
    "TS": {"ec": ["4\\.2\\.3\\.1"], "text": ["THREONINE SYNTHASE", "\\bTS\\b"]},
    "CGS": {"ec": ["2\\.5\\.1\\.48"], "text": ["CYSTATHIONINE GAMMA[- ]SYNTHASE", "\\bCGS\\b", "\\bMTO1\\b"]},
    "CBS": {"ec": ["4\\.2\\.1\\.22"], "text": ["CYSTATHIONINE BETA[- ]SYNTHASE(?!.*(?:DOMAIN|FAMILY))"]},
    "CBL": {"ec": ["4\\.4\\.1\\.8"], "text": ["CYSTATHIONINE BETA LYASE", "\\bCGL\\b", "\\bCBL\\b"]},
    "MS2": {"ec": ["2\\.1\\.1\\.13", "2\\.1\\.1\\.14"], "text": ["METHIONINE SYNTHASE", "5-METHYLTETRAHYDRO.*HOMOCYSTEINE METHYLTRANSFERASE", "\\bMS\\d*\\b"]},
    "SAMS": {"ec": ["2\\.5\\.1\\.6"], "text": ["S-ADENOSYLMETHIONINE SYNTHETASE", "METHIONINE ADENOSYLTRANSFERASE", "\\bSAMS\\b", "\\bMAT\\d*\\b"]},
    "SAHH": {"ec": ["3\\.3\\.1\\.1"], "text": ["S-ADENOSYLHOMOCYSTEINASE", "ADENOSYLHOMOCYSTEINASE", "\\bSAHH\\b"]},
    "DHDPS": {"ec": ["4\\.3\\.3\\.7"], "text": ["DIHYDRODIPICOLINATE SYNTHASE", "\\bDHDPS\\b"]},
    "DHDPR": {"ec": ["1\\.17\\.1\\.8"], "text": ["DIHYDRODIPICOLINATE REDUCTASE", "\\bDHDPR\\b"]},
    "TDH": {"ec": ["4\\.3\\.1\\.19"], "text": ["THREONINE DEHYDRATASE", "\\bTDH\\b"]},
    "MGL": {"ec": ["4\\.4\\.1\\.11"], "text": ["METHIONINE GAMMA", "METHIONINASE", "\\bMGL\\b"]},
    "AIP1": {"ec": ["1\\.1\\.1\\.86"], "text": ["ACETOHYDROXY ACID ISOMEROREDUCTASE", "REDUCTOISOMERASE"]},
    "DHAD": {"ec": ["4\\.2\\.1\\.9"], "text": ["DIHYDROXYACID DEHYDRATASE", "\\bDHAD\\b"]},
    "BCAT": {"ec": ["2\\.6\\.1\\.42"], "text": ["BRANCHED-CHAIN AMINOTRANSFERASE", "\\bBCAT\\b"]},
    "KMTB": {"text": ["\\bKMTB\\b", "METHYLTHIOBUTANOATE"]},
    "SAMDC": {"ec": ["4\\.1\\.1\\.50"], "text": ["ADENOSYLMETHIONINE DECARBOXYLASE", "\\bSAMDC\\b", "\\bAMD\\d*\\b"]},
    "ARD": {"ec": ["1\\.13\\.11\\.54"], "text": ["ACIREDUCTONE DIOXYGENASE", "\\bARD\\d*\\b"]},
    "SPD": {"ec": ["2\\.5\\.1\\.16"], "text": ["SPERMIDINE SYNTHASE", "\\bSPDS?\\b", "\\bSPD\\d*\\b"]},
    "MMT": {"ec": ["2\\.1\\.1\\.12"], "text": ["METHIONINE S-METHYLTRANSFERASE", "\\bMMT\\b"]},
    "HMT": {"ec": ["2\\.1\\.1\\.10"], "text": ["HOMOCYSTEINE S-METHYLTRANSFERASE", "\\bHMT[-0-9]*\\b"]},
    "ACS": {"ec": ["4\\.4\\.1\\.14"], "text": ["ACC SYNTHASE", "AMINOCYCLOPROPANE.*SYNTHASE", "\\bACS\\d+\\b"]},
    "ACO": {"ec": ["1\\.14\\.17\\.4"], "text": ["ACC OXIDASE", "AMINOCYCLOPROPANE.*OXIDASE", "\\bACO\\d*\\b"]}
  },
  "curated_gene_ids": {
    "ASP": ["AT1G62800", "AT2G30970", "AT4G31990", "AT5G11520", "AT5G19550"],
    "APS": ["AT1G19920", "AT3G22890", "AT4G14680", "AT5G43780"],
    "AK": ["AT1G31230", "AT3G02020", "AT4G19710", "AT5G13280", "AT5G14060"],
    "ASDH": ["AT1G14810"],
    "SERAT": ["AT1G55920", "AT2G17640", "AT3G13110", "AT4G35640", "AT5G56760"],
    "OAS": ["AT1G55880", "AT2G43750", "AT3G04940", "AT3G22460", "AT3G59760", "AT3G61440", "AT4G14880", "AT5G28020", "AT5G28030"],
    "GLY3": ["AT1G53580"],
    "SAL": ["AT5G63980", "AT5G64000"],
    "AOS": ["AT1G55880", "AT2G43750", "AT3G04940", "AT3G22460", "AT3G59760", "AT3G61440", "AT4G14880", "AT5G28020", "AT5G28030"],
    "CS26": ["AT1G55880", "AT2G43750", "AT3G04940", "AT3G22460", "AT3G59760", "AT3G61440", "AT4G14880", "AT5G28020", "AT5G28030"],
    "CGS": ["AT1G33320", "AT3G01120"],
    "CGS1": ["AT1G33320", "AT3G01120"],
    "MTO1": ["AT1G33320", "AT3G01120"],
    "CBS": ["AT1G65320", "AT1G80090", "AT4G27460", "AT4G34120", "AT4G36910", "AT5G10860"],
    "CBL": ["AT3G57050"],
    "MS2": ["AT3G03780", "AT5G17920", "AT5G20980"],
    "SAMS": ["AT1G02500", "AT2G36880", "AT3G17390", "AT4G01850"],
    "SAMDC": ["AT3G02470", "AT3G25570", "AT5G15950", "AT5G18930"],
    "SPD": ["AT1G23820", "AT1G70310", "AT5G53120"],
    "ARD": ["AT2G26400", "AT4G14710", "AT4G14716", "AT5G43850"],
    "DHDPS": ["AT2G45440", "AT3G60880"],
    "DHDPR": ["AT2G44040", "AT3G59890"],
    "HTPR": ["AT3G14390", "AT3G53580", "AT4G33680", "AT5G11880"],
    "SDH": ["AT1G50450", "AT4G33150", "AT5G39410"],
    "ALDH": ["AT1G54100"],
    "LPD": ["AT1G48030", "AT3G16950", "AT3G17240", "AT4G16155"],
    "AACT": ["AT4G26910", "AT5G55070"],
    "TDH": ["AT3G10050"],
    "CSR": ["AT2G31810", "AT3G48560", "AT5G16290"],
    "AIP1": ["AT3G58610"],
    "DHAD": ["AT3G23940"],
    "BCAT": ["AT1G10060", "AT1G10070", "AT1G50090", "AT1G50110", "AT3G19710", "AT3G49680", "AT5G65780"],
    "MGL": ["AT1G64660"],
    "ACS": ["AT1G01480", "AT2G22810", "AT3G49700", "AT3G61510", "AT4G08040", "AT4G11280", "AT4G26200", "AT4G37770", "AT5G65800"],
    "ACO": ["AT1G05010", "AT1G12010", "AT1G62380", "AT1G77330", "AT2G19590"],
    "HMT": ["AT3G22740", "AT3G25900", "AT3G63250"]
  },
  "curated_only_steps": ["AACT", "AIP1", "ALDH", "APS", "BCAT", "CSR", "DHAD", "DHDPR", "DHDPS", "HTPR", "LPD", "MS2", "SAMS", "SDH", "TDH"],
  "step_symbol_patterns": {
    "GS": ["^GLN[12]?", "^GS[12]?$"],
    "ASP": ["^AAT\\d*$", "^GOT\\d*$", "ASPARTATE.*AMINOTRANSFERASE"],
    "ASN": ["^ASN\\d*$", "ASPARAGINE SYNTHETASE"],
    "AS": ["^AS\\d*$", "ASPARAGINE SYNTHETASE"],
    "ASPG": ["^ASPG", "ASPARAGINASE"],
    "APS": ["^APS\\d*$", "^ATPS\\d*$", "ATP SULFURYLASE", "SULFATE ADENYLYLTRANSFERASE"],
    "APK": ["^APK\\d*$", "^APSK", "APS KINASE"],
    "SAL": ["^SAL\\d*$"],
    "APR": ["^APR\\d*$", "APS REDUCTASE"],
    "GLY3": ["^GLY3$", "GLYOXALASE"],
    "SIR": ["^SIR$", "SULFITE REDUCTASE"],
    "SERAT": ["^SERAT", "^SAT\\d*$", "SERINE ACETYLTRANSFERASE"],
    "OAS": ["^OAS", "OAS.?TL", "CYSTEINE SYNTHASE"],
    "AOS": ["^OAS", "OAS.?TL", "CYSTEINE SYNTHASE"],
    "CS26": ["^CS26$", "^CYS", "CYSTEINE SYNTHASE"],
    "CYSK": ["^CYSK", "CYSTEINE SYNTHASE"],
    "AK": ["^AK\\d*$", "ASPARTOKINASE", "AK.HSDH"],
    "ASDH": ["^ASDH", "AK.HSDH", "HOMOSERINE DEHYDROGENASE", "ASPARTATE SEMIALDEHYDE"],
    "HK": ["^HK\\d*$", "^HSK", "HOMOSERINE KINASE"],
    "TS": ["^TS\\d*$", "THREONINE SYNTHASE"],
    "CGS": ["^CGS\\d*$", "^MTO1$", "CYSTATHIONINE GAMMA"],
    "CGS1": ["^CGS\\d*$", "^MTO1$", "CYSTATHIONINE GAMMA"],
    "MTO1": ["^CGS\\d*$", "^MTO1$", "CYSTATHIONINE GAMMA"],
    "CBS": ["^CBS$", "CYSTATHIONINE BETA[- ]SYNTHASE(?!.*(?:DOMAIN|FAMILY))"],
    "CBL": ["^CBL\\d*$", "^CGL\\d*$", "CYSTATHIONINE BETA LYASE"],
    "MS2": ["^MS\\d*$", "METHIONINE SYNTHASE"],
    "SAMS": ["^SAMS\\d*$", "^MAT\\d*$", "ADENOSYLMETHIONINE SYNTH"],
    "SAHH": ["^SAHH", "ADENOSYLHOMOCYSTEINASE"],
    "DHDPS": ["^DHDPS", "DIHYDRODIPICOLINATE SYNTHASE"],
    "DHDPR": ["^DHDPR", "DIHYDRODIPICOLINATE REDUCTASE"],
    "HTPR": ["^HTPR"],
    "SDH": ["^SDH"],
    "ALDH": ["^ALDH"],
    "LPD": ["^LPD"],
    "OGDH": ["^OGDH"],
    "AACT": ["^AACT"],
    "TDH": ["^TDH", "THREONINE DEHYDRATASE"],
    "MGL": ["^MGL", "METHIONINE GAMMA", "METHIONINASE"],
    "CSR": ["^CSR"],
    "KRI": ["^KRI", "KETO.?ACID REDUCTOISOMERASE"],
    "AIP1": ["^AIP", "ACETOHYDROXY", "REDUCTOISOMERASE"],
    "DHAD": ["^DHAD", "DIHYDROXYACID DEHYDRATASE"],
    "BCAT": ["^BCAT", "BRANCHED.?CHAIN AMINOTRANSFERASE"],
    "ARD": ["^ARD", "ACIREDUCTONE"],
    "TAT": ["^TAT"],
    "KMTB": ["^KMTB"],
    "DHKMP": ["^DHKMP"],
    "MNT": ["^MNT"],
    "MTK": ["^MTK"],
    "MTI": ["^MTI"],
    "DEP1": ["^DEP1"],
    "SAMDC": ["^SAMDC", "^AMD\\d*$", "ADENOSYLMETHIONINE DECARBOXYLASE"],
    "SPD": ["^SPD", "^SPDS", "SPERMIDINE SYNTHASE"],
    "MMT": ["^MMT", "METHIONINE S.METHYLTRANSFERASE"],
    "HMT": ["^HMT", "HOMOCYSTEINE S.METHYLTRANSFERASE"],
    "MET": ["^MET\\d*$"],
    "ACS": ["^ACS\\d*$", "ACC SYNTHASE"],
    "ACO": ["^ACO\\d*$", "ACC OXIDASE"],
    "EFE": ["^EFE"]
  },
  "step_col_candidates": ["step", "step_id", "pathway_step", "reaction", "reaction_name", "enzyme", "enzyme_name"],
  "symbol_col_candidates": ["label", "Symbol", "symbol", "gene", "gene_symbol", "gene_name", "gene_synonym", "Gene.Names"],
  "gene_col_candidates": ["gene_id", "GeneID", "TAIR", "locus", "locus_tag", "id"],
  "fc_col_candidates": ["log2FoldChange", "log2FC", "logFC", "fold_change", "FC"],
  "p_col_candidates": ["pValue", "pvalue", "p.value", "padj", "FDR", "adj.P.Val"],
  "ec_col_candidates": ["EC.number", "EC", "EC_number", "ec"],
  "filter_col_candidates": ["result_type", "data_type", "measurement", "source", "assay", "layer", "omics"],
  "text_col_candidates": ["Symbol", "symbol", "gene", "gene_symbol", "gene_name", "gene_synonym", "Gene.Names", "Protein.names", "protein", "protein_name", "short_description", "description", "Curator_summary", "Computational_description", "Pathway", "Gene.Ontology..biological.process.", "Gene.Ontology..molecular.function."]
})---"

default_background_svg <- r"---(<svg xmlns="http://www.w3.org/2000/svg" width="1600" height="1243" viewBox="-10 -10 3032 2356">
  <title>Methionine metabolism and connected pathways</title>
  <desc>Expression boxes are grouped by reaction. Solid arrows show direct connections. Dashed arrows indicate omitted intermediates.</desc>
  <defs>
    <marker id="reaction_arrow" markerWidth="21" markerHeight="19" viewBox="0 0 21 19"
            refX="20" refY="9.5" orient="auto-start-reverse" markerUnits="userSpaceOnUse">
      <path d="M0 0 21 9.5 0 19Z" fill="#44545a"/>
    </marker>
  </defs>
  <rect x="-10" y="-10" width="3032" height="2356" fill="#ffffff"/>
  <g transform="scale(0.90 0.72) translate(-312 -60)">
    <g id="reaction_arrows" fill="none" stroke="#44545a" stroke-width="6"
       stroke-linecap="round" stroke-linejoin="round">
      <g id="direct_reactions" marker-end="url(#reaction_arrow)">
        <!-- Sulfur assimilation and cysteine synthesis -->
        <path d="M957 515v117"/>
        <path d="M866 699H568"/>
        <path d="M957 766v141"/>
        <path d="M957 1041v113" marker-start="url(#reaction_arrow)"/>
        <path d="M466 764v121h455v-116"/>
        <path d="M843 1224H730V977H851"/>
        <path d="M1075 1557H1274"/>
        <path d="M576 1939h-218v-382h275" marker-start="url(#reaction_arrow)"/>
        <path d="M864 1627V1849H1050"/>
        <path d="M1462 1849H1509V1606"/>

        <!-- Aspartate, threonine, and methionine -->
        <path d="M1182 307H695"/>
        <path d="M1573 308H1757" marker-start="url(#reaction_arrow)"/>
        <path d="M2179 292h618"/>
        <path d="M2797 323h-618"/>
        <path d="M1969 375v137"/>
        <path d="M1969 645l1.5 124"/>
        <path d="M1970.4 903l-1.4 129" marker-start="url(#reaction_arrow)"/>
        <path d="M1968.5 1165l-1.5 126"/>
        <path d="M2434 1358H2894"/>
        <path d="M3082 1425V1586"/>
        <path d="M1969 1424V1761"/>
        <path d="M1969 1894V2043"/>
        <path d="M1969 2176V2364"/>

        <!-- SAM cycle, ethylene, and methionine salvage -->
        <path d="M1969 2497V2867"/>
        <path d="M3266 2615H1993V2498"/>
        <path d="M2020 2498v78h1247"/>
        <path d="M2172 2431H2934Q2982 2431 2982 2371V1708"/>
        <path d="M2070 2934H2415V2784"/>
        <path d="M2415 2679V2119H2188"/>
        <path d="M2415 2119V1837H2180"/>
        <path d="M1868 2934H1399"/>
        <path d="M1183 2934H924.5Q875.5 2934 875.5 2995V3170"/>
        <path d="M1969 3013v165q0 69-83 69H958"/>
        <path d="M1969 3178q24 59 122 59"/>
        <path d="M2295 3237H2841"/>
        <path d="M796 3224H554Q505 3224 505 3163V2959"/>
        <path d="M505 2760V2562"/>
        <path d="M505 2448V2280Q505 2219 554 2219H995"/>
        <path d="M1202 2219H1807Q1856 2219 1856 2280V2368"/>
      </g>
      <g id="reaction_joins">
        <path d="M957 1287C957 1435 1095 1557 1170 1557"/>
        <path d="M1592 1548C1770 1548 1900 1562 1969 1638"/>
      </g>
      <g id="skipped_reactions" stroke-dasharray="12 13" marker-end="url(#reaction_arrow)">
        <path d="M2465 835h241V426h261"/>
        <path d="M3104 492v218"/>
        <path d="M3104 835v367h65"/>
        <path d="M3082 1708V2170H3136"/>
        <path d="M3082 2170V2312H3136"/>
      </g>
    </g>

  </g>
  <g id="metabolite_labels" fill="#20272a" font-family="Liberation Sans, Arial, sans-serif" font-size="54">
    <text class="major" x="47" y="198">Glutamine</text>
    <text class="major" x="806" y="199">Glutamate</text>
    <text class="major" x="1335" y="200">Aspartate</text>
    <text class="major" x="2256" y="200">Asparagine</text>
    <text x="580" y="301" text-anchor="middle">Sulfate</text>
    <text x="580" y="482" text-anchor="middle">APS</text>
    <text x="136" y="482" text-anchor="middle">PAPS</text>
    <text x="580" y="679" text-anchor="middle">Sulfite</text>
    <text x="580" y="857" text-anchor="middle">Sulfide</text>
    <text x="263" y="1372">Serine</text>
    <text x="307" y="1101">O-acetylserine</text>
    <text x="850" y="1303" text-anchor="middle">Sulfocysteine</text>
    <text class="major" x="887" y="1087">Cysteine</text>
    <text x="1302" y="396">Aspartyl phosphate</text>
    <text x="1294" y="580">Aspartate semialdehyde</text>
    <text x="1310" y="769">Homoserine</text>
    <text x="1295" y="955">O-phosphohomoserine</text>
    <text class="major" x="2493" y="956" text-anchor="middle">Threonine</text>
    <text x="1491.3" y="1293" text-anchor="middle">Cystathionine</text>
    <text x="1491.3" y="1497" text-anchor="middle">Homocysteine</text>
    <text class="major" x="1491.3" y="1728" text-anchor="middle">Methionine</text>
    <text class="major" x="1491.3" y="2091" text-anchor="middle">SAM</text>
    <text x="1892.7" y="1943" text-anchor="middle">SAH</text>
    <text x="2694" y="1844">SMM</text>
    <text x="879.3" y="2091" text-anchor="middle">dSAM</text>
    <text class="major" x="2299" y="2308">Ethylene</text>
    <text x="1628" y="2308">ACC</text>
    <text x="452" y="2299">MTA</text>
    <text x="174" y="2011" text-anchor="middle">MNT/MTK</text>
    <text x="174" y="2070" text-anchor="middle">MTI/DEP1</text>
    <text x="174" y="1779" text-anchor="middle">DHKMP</text>
    <text x="634" y="1570">KMTB</text>
    <text x="2493" y="1159" text-anchor="middle">2-Oxobutyrate</text>
    <text x="2565" y="1538">Isoleucine</text>
    <text x="2565" y="1640">Valine</text>
    <text class="major" x="2410" y="285">Lysine</text>
    <text x="2408" y="529">2-Aminoadipate</text>
    <text x="2592" y="843">Citrate cycle</text>
  </g>
  <g id="branch_labels" font-family="Liberation Sans, Arial, sans-serif" font-size="30"
     font-weight="700" fill="#2f535b">
    <g transform="translate(48 318)">
      <rect y="-35" width="299" height="50" rx="8" stroke="#7398aa"/>
      <text x="15" y="0">Sulfur assimilation</text>
    </g>
    <g transform="translate(48 944)">
      <rect y="-35" width="302" height="50" rx="8" stroke="#ab8c52"/>
      <text x="15" y="0">Cysteine synthesis</text>
    </g>
    <g transform="translate(2670 280)">
      <rect y="-35" width="299" height="50" rx="8" stroke="#b28492"/>
      <text x="15" y="0">Lysine metabolism</text>
    </g>
    <g transform="translate(2525 1030)">
      <rect y="-35" width="439" height="50" rx="8" stroke="#7398aa"/>
      <text x="15" y="0">Branched-chain amino acids</text>
    </g>
    <g transform="translate(48 1480)">
      <rect y="-35" width="307" height="50" rx="8" stroke="#749886"/>
      <text x="15" y="0">Methionine salvage</text>
    </g>
  </g>
  <g id="arrow_key" transform="translate(2535 1944)" font-family="Liberation Sans, Arial, sans-serif"
     font-size="29" fill="#27363d">
    <path d="M0 0h73" fill="none" stroke="#44545a" stroke-width="4" marker-end="url(#reaction_arrow)"/>
    <text x="98" y="10">Direct reaction</text>
    <path d="M0 51h73" fill="none" stroke="#44545a" stroke-width="4" stroke-dasharray="9 9"
          marker-end="url(#reaction_arrow)"/>
    <text x="98" y="61">Intermediates omitted</text>
  </g>
  <style>
    .major { font-size: 60px; font-weight: 700; fill: #183b43; }
    #branch_labels rect { fill: none; stroke-width: 2.5; }
    #expression_overlay, #expression_legend text { font-family: Liberation Sans, Arial, sans-serif; }
    #expression_legend rect:first-of-type { stroke: #bccbd0; }
  </style>
  <g id="expression_legend" transform="translate(2535 2061)"/>
</svg>)---"

if (sys.nframe() == 0L) {
  tryCatch(main(), error = function(error) {
    message("ERROR: ", conditionMessage(error))
    quit(status = 1L)
  })
}
