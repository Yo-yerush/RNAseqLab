# Helper functions for the local RNA-seq dashboard app
# Adapted from the user's existing DESeq2/GO/REVIGO scripts into app-safe functions.

`%||%` <- function(a, b) if (!is.null(a)) a else b

clean_tair_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("\\..*$", "", x)
  toupper(x)
}

clean_gene_id <- function(x) {
  x <- trimws(as.character(x))
  sub("\\.[0-9]+$", "", x)
}

gene_join_key <- function(x) {
  x <- clean_gene_id(x)
  x <- sub("^.*:", "", x)
  toupper(x)
}

normalize_orgdb_gene_keys <- function(x, orgdb = NULL, keytype = NULL) {
  keytype <- toupper(keytype %||% "")
  out <- clean_gene_id(x)

  # org.EcK12.eg.db stores most E. coli K-12 Blattner b-numbers as ECK aliases.
  # RefSeq accessions such as NP_414542 are handled by REFSEQ/ACCNUM directly.
  if (identical(orgdb, "org.EcK12.eg.db") && identical(keytype, "ALIAS")) {
    hit <- grepl("^b[0-9]{4}$", out, ignore.case = TRUE)
    out[hit] <- paste0("ECK", sub("^[bB]", "", out[hit]))
  }

  out
}

as_numeric_p <- function(x) {
  if (is.numeric(x)) return(x)
  x <- trimws(as.character(x))
  x <- gsub(",", "", x)
  x <- gsub("^<\\s*", "", x)
  x <- gsub("^>\\s*", "", x)
  suppressWarnings(as.numeric(x))
}

first_existing_col <- function(df, candidates) {
  nms <- names(df)
  nms_low <- tolower(nms)
  cand_low <- tolower(candidates)
  hit <- match(cand_low, nms_low)
  hit <- hit[!is.na(hit)]
  if (length(hit) == 0) return(NULL)
  nms[hit[1]]
}

count_fixed_matches <- function(x, pattern) {
  matches <- gregexpr(pattern, x, fixed = TRUE)[[1]]
  if (length(matches) == 1 && matches[1] == -1L) 0L else length(matches)
}

is_remote_path <- function(path) {
  grepl("^(https?|ftp)://", path, ignore.case = TRUE)
}

DEFAULT_ARABIDOPSIS_DESCRIPTION_URL <- "https://github.com/Yo-yerush/RA_lab_db/raw/refs/heads/main/description_files/At_custom_description_file.csv.gz"
DEFAULT_HUMAN_DESCRIPTION_URL <- "https://github.com/Yo-yerush/RA_lab_db/raw/refs/heads/main/description_files/Hs_description_file.csv.gz"
DEFAULT_MG1655_DESCRIPTION_URL <- "https://raw.githubusercontent.com/Yo-yerush/RA_lab_db/refs/heads/main/description_files/MG1655_description_file.csv"
DEFAULT_TAIR_TE_URL <- "https://raw.githubusercontent.com/Yo-yerush/RA_lab_db/refs/heads/main/description_files/TAIR10_Transposable_Elements.txt"
DEFAULT_TAIR_GENE_RANGES_URL <- "https://raw.githubusercontent.com/Yo-yerush/RA_lab_db/refs/heads/main/description_files/TAIR_genes_short.csv"
DEFAULT_AT_GENE_FAMILIES_URL <- "https://raw.githubusercontent.com/Yo-yerush/RA_lab_db/refs/heads/main/description_files/gene_families_sep_29_09_update.txt"
DEFAULT_HGNC_FAMILY_URL <- "https://storage.googleapis.com/public-download-files/hgnc/csv/csv/genefamily_db_tables/family.csv"
DEFAULT_HGNC_GENE_HAS_FAMILY_URL <- "https://storage.googleapis.com/public-download-files/hgnc/csv/csv/genefamily_db_tables/gene_has_family.csv"
DEFAULT_HGNC_COMPLETE_SET_URL <- "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
PMN_PATHWAYS_BASE_URL <- "https://plantcyc-ftp.storage.googleapis.com/pmn/Pathways/Data_dumps/PMN15.5_January2023/pathways"
PMN_PATHWAYS_DATE <- "20230103"

default_description_file_url <- function(tax_id = 3702) {
  tax_id <- suppressWarnings(as.integer(tax_id))
  if (identical(tax_id, 3702L)) return(DEFAULT_ARABIDOPSIS_DESCRIPTION_URL)
  if (identical(tax_id, 9606L)) return(DEFAULT_HUMAN_DESCRIPTION_URL)
  if (identical(tax_id, 511145L)) return(DEFAULT_MG1655_DESCRIPTION_URL)
  NULL
}

infer_table_delimiter <- function(path) {
  path_low <- tolower(sub("[?#].*$", "", path))
  ext <- tolower(tools::file_ext(path_low))
  if (grepl("\\.csv\\.gz$", path_low) || ext == "csv") return(",")
  if (grepl("\\.(tsv|txt)\\.gz$", path_low) || ext %in% c("tsv", "txt")) return("\t")
  "\t"
}

detect_table_delimiter <- function(path) {
  con <- if (grepl("\\.gz$", tolower(path))) gzfile(path, open = "rt") else file(path, open = "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, n = 20, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  if (length(lines) == 0) return("\t")

  header <- lines[1]
  tab_count <- count_fixed_matches(header, "\t")
  comma_count <- count_fixed_matches(header, ",")
  if (tab_count == 0 && comma_count == 0) return(NULL)
  if (comma_count > tab_count) "," else "\t"
}

read_delimited_table <- function(path, delim, header = TRUE) {
  if (requireNamespace("readr", quietly = TRUE)) {
    return(readr::read_delim(
      path,
      delim = delim,
      col_names = isTRUE(header),
      show_col_types = FALSE,
      guess_max = 100000
    ))
  }
  if (is_remote_path(path)) {
    con <- if (grepl("\\.gz([?#].*)?$", tolower(path))) gzcon(url(path, open = "rb")) else url(path, open = "rt")
    on.exit(close(con), add = TRUE)
  } else if (grepl("\\.gz$", tolower(path))) {
    con <- gzfile(path, open = "rt")
    on.exit(close(con), add = TRUE)
  } else {
    con <- path
  }
  utils::read.table(con, header = TRUE, sep = delim, check.names = FALSE, quote = "\"", comment.char = "")
}

read_excel_table <- function(path) {
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop("Missing required package: readxl. Run install_packages.R, then restart the app.")
  }
  readxl::read_excel(path)
}

read_any_table <- function(path, delim = NULL, source_name = path) {
  ext <- tolower(tools::file_ext(source_name))
  path_low <- tolower(source_name)
  if (ext %in% c("xlsx", "xls")) {
    return(read_excel_table(path))
  }
  if (is.null(delim)) {
    delim <- if (is_remote_path(path)) infer_table_delimiter(path) else detect_table_delimiter(path)
  }
  if (is.null(delim)) {
    delim <- infer_table_delimiter(path)
  }
  if (grepl("\\.csv\\.gz$", path_low)) {
    return(read_delimited_table(path, delim))
  }
  if (grepl("\\.(tsv|txt)\\.gz$", path_low)) {
    return(read_delimited_table(path, delim))
  }
  if (ext %in% c("csv", "txt", "tsv")) {
    return(read_delimited_table(path, delim))
  }
  read_delimited_table(path, delim)
}

normalize_range_seqnames <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("^chr", "", x, ignore.case = TRUE)
  toupper(x)
}

load_tair_gene_ranges <- function(gene_ranges_file = DEFAULT_TAIR_GENE_RANGES_URL) {
  genes <- as.data.frame(read_any_table(gene_ranges_file, delim = ","), check.names = FALSE)
  needed <- c("seqnames", "start", "end", "strand", "gene_id")
  missing <- setdiff(needed, names(genes))
  if (length(missing)) stop("TAIR gene ranges file is missing columns: ", paste(missing, collapse = ", "))
  genes$gene_id <- clean_tair_id(genes$gene_id)
  genes$seqnames <- normalize_range_seqnames(genes$seqnames)
  genes$start <- suppressWarnings(as.integer(genes$start))
  genes$end <- suppressWarnings(as.integer(genes$end))
  genes$strand <- as.character(genes$strand)
  genes <- genes[!is.na(genes$start) & !is.na(genes$end) & nzchar(genes$gene_id), , drop = FALSE]
  flip <- genes$start > genes$end
  if (any(flip)) {
    old_start <- genes$start[flip]
    genes$start[flip] <- genes$end[flip]
    genes$end[flip] <- old_start
  }
  genes[!duplicated(genes$gene_id), , drop = FALSE]
}

load_tair_te_ranges <- function(te_file = DEFAULT_TAIR_TE_URL) {
   te <- as.data.frame(read_any_table(te_file, delim = "\t"), check.names = FALSE)
   te$seqnames <- paste0("chr", sub(".*AT([0-9])TE.*", "\\1", te$Transposon_Name))
#   id_col <- first_existing_col(te, c("Transposon_Name", "TE_id", "te_id", "ID", "Name"))
#   family_col <- first_existing_col(te, c("Transposon_Family", "TE_Family", "family"))
#   super_col <- first_existing_col(te, c("Transposon_Super_Family", "TE_Super_Family", "superfamily", "super_family"))
#   chr_col <- first_existing_col(te, c("seqnames", "Seqnames", "chromosome", "Chromosome", "chr", "Chr", "Transposon_Chromosome", "Transposon_chr", "Transposon_Chr"))
#   start_col <- first_existing_col(te, c("start", "Start", "Transposon_min_Start", "Transposon_Start", "min_Start", "Minimum_Start"))
#   end_col <- first_existing_col(te, c("end", "End", "Transposon_max_End", "Transposon_End", "max_End", "Maximum_End"))
  id_col <- "Transposon_Name"
  family_col <- "Transposon_Family"
  super_col <- "Transposon_Super_Family"
  chr_col <- "seqnames"
  start_col <- "Transposon_min_Start"
  end_col <- "Transposon_max_End"
  selected_cols <- list(
    "TE id" = id_col,
    "TE family" = family_col,
    "TE super-family" = super_col,
    "chromosome/seqnames" = chr_col,
    "start" = start_col,
    "end" = end_col
  )
  missing_cols <- names(selected_cols)[vapply(selected_cols, is.null, logical(1))]
  if (length(missing_cols) > 0) {
    stop(
      "TAIR10 TE file is missing required range columns: ",
      paste(missing_cols, collapse = ", "),
      ". Available columns: ",
      paste(names(te), collapse = ", ")
    )
  }
  out <- data.frame(
    TE_id = trimws(as.character(te[[id_col]])),
    TE_family = trimws(as.character(te[[family_col]])),
    TE_super_family = trimws(as.character(te[[super_col]])),
    seqnames = normalize_range_seqnames(te[[chr_col]]),
    TE_start = suppressWarnings(as.integer(te[[start_col]])),
    TE_end = suppressWarnings(as.integer(te[[end_col]])),
    stringsAsFactors = FALSE
  )
  out <- out[!is.na(out$TE_start) & !is.na(out$TE_end) & nzchar(out$TE_id), , drop = FALSE]
  flip <- out$TE_start > out$TE_end
  if (any(flip)) {
    old_start <- out$TE_start[flip]
    out$TE_start[flip] <- out$TE_end[flip]
    out$TE_end[flip] <- old_start
  }
  out
}

make_gene_overlap_windows <- function(gene_ranges, region = c("upstream", "downstream", "both", "gene_body"),
                                      flank_bp = 2000) {
  region <- match.arg(region)
  flank_bp <- suppressWarnings(as.integer(flank_bp %||% 2000))
  if (!is.finite(flank_bp) || is.na(flank_bp) || flank_bp < 0) flank_bp <- 2000
  genes <- as.data.frame(gene_ranges, check.names = FALSE)
  make_one <- function(label) {
    out <- genes
    out$overlap_region <- label
    plus <- out$strand != "-"
    if (identical(label, "gene_body")) {
      out$window_start <- out$start
      out$window_end <- out$end
    } else if (identical(label, "upstream")) {
      out$window_start <- ifelse(plus, out$start - flank_bp, out$end + 1)
      out$window_end <- ifelse(plus, out$start - 1, out$end + flank_bp)
    } else {
      out$window_start <- ifelse(plus, out$end + 1, out$start - flank_bp)
      out$window_end <- ifelse(plus, out$end + flank_bp, out$start - 1)
    }
    out$window_start <- pmax(1L, as.integer(out$window_start))
    out$window_end <- pmax(1L, as.integer(out$window_end))
    out[out$window_start <= out$window_end, , drop = FALSE]
  }
  if (identical(region, "both")) return(rbind(make_one("upstream"), make_one("downstream")))
  make_one(region)
}

empty_te_overlap_table <- function() {
  data.frame(
    gene_id = character(),
    seqnames = character(),
    gene_start = integer(),
    gene_end = integer(),
    strand = character(),
    overlap_region = character(),
    window_start = integer(),
    window_end = integer(),
    TE_id = character(),
    TE_family = character(),
    TE_super_family = character(),
    TE_start = integer(),
    TE_end = integer(),
    overlap_start = integer(),
    overlap_end = integer(),
    overlap_width = integer(),
    stringsAsFactors = FALSE
  )
}

find_te_gene_range_overlaps <- function(gene_windows, te_ranges) {
  if (is.null(gene_windows) || nrow(gene_windows) == 0 || is.null(te_ranges) || nrow(te_ranges) == 0) return(empty_te_overlap_table())
  if (requireNamespace("IRanges", quietly = TRUE)) {
    rows <- list()
    idx <- 1L
    for (chr in intersect(unique(gene_windows$seqnames), unique(te_ranges$seqnames))) {
      g <- gene_windows[gene_windows$seqnames == chr, , drop = FALSE]
      te <- te_ranges[te_ranges$seqnames == chr, , drop = FALSE]
      if (nrow(g) == 0 || nrow(te) == 0) next
      hits <- IRanges::findOverlaps(
        IRanges::IRanges(start = g$window_start, end = g$window_end),
        IRanges::IRanges(start = te$TE_start, end = te$TE_end)
      )
      if (length(hits) == 0) next
      qi <- S4Vectors::queryHits(hits)
      si <- S4Vectors::subjectHits(hits)
      rows[[idx]] <- data.frame(
        gene_id = g$gene_id[qi],
        seqnames = chr,
        gene_start = g$start[qi],
        gene_end = g$end[qi],
        strand = g$strand[qi],
        overlap_region = g$overlap_region[qi],
        window_start = g$window_start[qi],
        window_end = g$window_end[qi],
        TE_id = te$TE_id[si],
        TE_family = te$TE_family[si],
        TE_super_family = te$TE_super_family[si],
        TE_start = te$TE_start[si],
        TE_end = te$TE_end[si],
        overlap_start = pmax(g$window_start[qi], te$TE_start[si]),
        overlap_end = pmin(g$window_end[qi], te$TE_end[si]),
        stringsAsFactors = FALSE
      )
      rows[[idx]]$overlap_width <- pmax(0L, rows[[idx]]$overlap_end - rows[[idx]]$overlap_start + 1L)
      idx <- idx + 1L
    }
    out <- do.call(rbind, rows)
    if (is.null(out)) return(empty_te_overlap_table())
    rownames(out) <- NULL
    return(out)
  }
  rows <- list()
  idx <- 1L
  for (chr in intersect(unique(gene_windows$seqnames), unique(te_ranges$seqnames))) {
    g <- gene_windows[gene_windows$seqnames == chr, , drop = FALSE]
    te <- te_ranges[te_ranges$seqnames == chr, , drop = FALSE]
    for (i in seq_len(nrow(g))) {
      hit <- te$TE_start <= g$window_end[i] & te$TE_end >= g$window_start[i]
      if (!any(hit)) next
      h <- te[hit, , drop = FALSE]
      rows[[idx]] <- data.frame(
        gene_id = g$gene_id[i],
        seqnames = chr,
        gene_start = g$start[i],
        gene_end = g$end[i],
        strand = g$strand[i],
        overlap_region = g$overlap_region[i],
        window_start = g$window_start[i],
        window_end = g$window_end[i],
        TE_id = h$TE_id,
        TE_family = h$TE_family,
        TE_super_family = h$TE_super_family,
        TE_start = h$TE_start,
        TE_end = h$TE_end,
        overlap_start = pmax(g$window_start[i], h$TE_start),
        overlap_end = pmin(g$window_end[i], h$TE_end),
        stringsAsFactors = FALSE
      )
      rows[[idx]]$overlap_width <- pmax(0L, rows[[idx]]$overlap_end - rows[[idx]]$overlap_start + 1L)
      idx <- idx + 1L
    }
  }
  out <- do.call(rbind, rows)
  if (is.null(out)) return(empty_te_overlap_table())
  rownames(out) <- NULL
  out
}

keep_genes_with_both_region_overlaps <- function(overlaps) {
  if (is.null(overlaps) || nrow(overlaps) == 0 || !"overlap_region" %in% names(overlaps)) return(overlaps)
  regions_by_gene <- split(as.character(overlaps$overlap_region), overlaps$gene_id)
  keep_genes <- names(regions_by_gene)[vapply(regions_by_gene, function(x) {
    all(c("upstream", "downstream") %in% unique(x))
  }, logical(1))]
  overlaps[overlaps$gene_id %in% keep_genes, , drop = FALSE]
}

collapse_unique_values <- function(x) {
  x <- unique(as.character(x[!is.na(x) & nzchar(as.character(x))]))
  paste(sort(x), collapse = "; ")
}

make_overlapped_te_gene_table <- function(de_df, overlaps, alpha = 0.05, lfc_cutoff = 1,
                                          direction = c("all", "up", "down"), p_col = "padj") {
  direction <- match.arg(direction)
  de <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  de$gene_id <- clean_tair_id(de$gene_id)
  if (direction == "up") de <- de[de$DE_class == "up", , drop = FALSE]
  if (direction == "down") de <- de[de$DE_class == "down", , drop = FALSE]
  if (direction == "all") de <- de[de$DE_class %in% c("up", "down"), , drop = FALSE]
  de <- de[!duplicated(de$gene_id), , drop = FALSE]
  if (nrow(de) == 0 || is.null(overlaps) || nrow(overlaps) == 0) return(de[0, , drop = FALSE])
  overlaps <- overlaps[overlaps$gene_id %in% de$gene_id, , drop = FALSE]
  if (nrow(overlaps) == 0) return(de[0, , drop = FALSE])
  split_ov <- split(overlaps, overlaps$gene_id)
  ann <- do.call(rbind, lapply(names(split_ov), function(gene) {
    x <- split_ov[[gene]]
    data.frame(
      gene_id = gene,
      overlapped_TE_ids = collapse_unique_values(x$TE_id),
      overlapped_TE_families = collapse_unique_values(x$TE_family),
      overlapped_TE_super_families = collapse_unique_values(x$TE_super_family),
      overlap_regions = collapse_unique_values(x$overlap_region),
      overlapped_TE_count = length(unique(x$TE_id)),
      total_overlap_bp = sum(x$overlap_width, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }))
  out <- merge(ann, de, by = "gene_id", all.x = TRUE, sort = FALSE)
  order_cols <- intersect(c("padj", "pValue"), names(out))
  if (length(order_cols) > 0) {
    ord <- do.call(order, c(out[order_cols], list(na.last = TRUE)))
    out <- out[ord, , drop = FALSE]
  }
  out <- out[!duplicated(out$gene_id), , drop = FALSE]
  front <- c(
    "gene_id",
    "Symbol",
    "Short_description",
    "overlapped_TE_ids",
    "overlapped_TE_families",
    "overlapped_TE_super_families",
    "overlap_regions",
    "overlapped_TE_count",
    "total_overlap_bp"
  )
  front <- intersect(front, names(out))
  out[, c(front, setdiff(names(out), front)), drop = FALSE]
}

# Cached description table – loaded once per session
make_overlapped_te_family_counts <- function(overlaps) {
  if (is.null(overlaps) || nrow(overlaps) == 0) return(data.frame())
  keys <- unique(overlaps[, c("TE_family", "TE_super_family", "TE_id", "gene_id"), drop = FALSE])
  pairs <- unique(keys[, c("TE_family", "TE_super_family"), drop = FALSE])
  out <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    hit <- keys$TE_family == pairs$TE_family[i] & keys$TE_super_family == pairs$TE_super_family[i]
    data.frame(
      TE_family = pairs$TE_family[i],
      TE_super_family = pairs$TE_super_family[i],
      TE_count = length(unique(keys$TE_id[hit])),
      gene_count = length(unique(keys$gene_id[hit])),
      stringsAsFactors = FALSE
    )
  }))
  out[order(out$TE_count, out$gene_count, decreasing = TRUE), , drop = FALSE]
}

plot_overlapped_te_family_counts <- function(count_df, top_n = 20, plot_theme = "classic", font_family = "serif",
                                             color_palette = "default") {
  if (is.null(count_df) || nrow(count_df) == 0) return(NULL)
  top_n <- suppressWarnings(as.integer(top_n %||% 20))
  if (!is.finite(top_n) || is.na(top_n) || top_n < 1) top_n <- 20
  d <- head(count_df[order(count_df$TE_count, count_df$gene_count, decreasing = TRUE), , drop = FALSE], top_n)
  d$TE_family <- factor(d$TE_family, levels = rev(d$TE_family))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = TE_family, y = TE_count, fill = TE_super_family)) +
    ggplot2::geom_col(alpha = 0.88) +
    ggplot2::coord_flip() +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(x = NULL, y = "Overlapped TE count", fill = "TE super-family", title = "Overlapped TE families")
  levels_sf <- unique(as.character(d$TE_super_family))
  cols <- pca_palette_values(length(levels_sf), color_palette)
  if (!is.null(cols)) {
    names(cols) <- levels_sf
    p <- p + ggplot2::scale_fill_manual(values = cols, na.value = "grey70")
  }
  p
}

make_te_family_enrichment <- function(overlaps, te_ranges, background = c("all_tair10", "region_aware"),
                                      background_overlaps = NULL) {
  background <- match.arg(background)
  empty <- data.frame(
    TE_family = character(),
    TE_super_family = character(),
    observed_TE_count = integer(),
    background_TE_count = integer(),
    expected_TE_count = numeric(),
    fold_enrichment = numeric(),
    log2_enrichment = numeric(),
    pvalue = numeric(),
    padj = numeric(),
    background = character(),
    stringsAsFactors = FALSE
  )
  if (is.null(overlaps) || nrow(overlaps) == 0 || is.null(te_ranges) || nrow(te_ranges) == 0) return(empty)

  observed <- unique(overlaps[, c("TE_id", "TE_family", "TE_super_family"), drop = FALSE])
  observed <- observed[!is.na(observed$TE_id) & nzchar(observed$TE_id), , drop = FALSE]
  if (nrow(observed) == 0) return(empty)

  if (identical(background, "region_aware")) {
    if (is.null(background_overlaps) || nrow(background_overlaps) == 0) return(empty)
    bg <- unique(background_overlaps[, c("TE_id", "TE_family", "TE_super_family"), drop = FALSE])
  } else {
    bg <- unique(te_ranges[, c("TE_id", "TE_family", "TE_super_family"), drop = FALSE])
  }
  bg <- bg[!is.na(bg$TE_id) & nzchar(bg$TE_id), , drop = FALSE]
  if (nrow(bg) == 0) return(empty)

  observed <- observed[observed$TE_id %in% bg$TE_id, , drop = FALSE]
  if (nrow(observed) == 0) return(empty)
  observed_total <- length(unique(observed$TE_id))
  background_total <- length(unique(bg$TE_id))
  families <- sort(unique(observed$TE_family))
  families <- families[!is.na(families) & nzchar(families)]
  if (length(families) == 0) return(empty)

  out <- do.call(rbind, lapply(families, function(fam) {
    obs_ids <- unique(observed$TE_id[observed$TE_family == fam])
    bg_ids <- unique(bg$TE_id[bg$TE_family == fam])
    a <- length(obs_ids)
    b <- max(length(bg_ids) - a, 0L)
    c_other <- observed_total - a
    d <- max((background_total - length(bg_ids)) - c_other, 0L)
    mat <- matrix(c(a, b, c_other, d), nrow = 2, byrow = TRUE)
    pval <- tryCatch(stats::fisher.test(mat, alternative = "greater")$p.value, error = function(e) NA_real_)
    expected <- observed_total * length(bg_ids) / background_total
    fold <- (a + 0.5) / (expected + 0.5)
    sf <- bg$TE_super_family[bg$TE_family == fam]
    sf <- sf[!is.na(sf) & nzchar(sf)]
    data.frame(
      TE_family = fam,
      TE_super_family = if (length(sf) > 0) names(sort(table(sf), decreasing = TRUE))[1] else "",
      observed_TE_count = a,
      background_TE_count = length(bg_ids),
      expected_TE_count = expected,
      fold_enrichment = fold,
      log2_enrichment = log2(fold),
      pvalue = pval,
      stringsAsFactors = FALSE
    )
  }))
  out$padj <- stats::p.adjust(out$pvalue, method = "BH")
  out$background <- if (identical(background, "region_aware")) "Region-aware TEs" else "All TAIR10 TEs"
  out[order(out$padj, -out$observed_TE_count, na.last = TRUE), , drop = FALSE]
}

plot_te_family_enrichment <- function(enrichment_df, top_n = 20, padj_cutoff = 0.05,
                                      plot_theme = "classic", font_family = "serif") {
  if (is.null(enrichment_df) || nrow(enrichment_df) == 0) return(NULL)
  top_n <- suppressWarnings(as.integer(top_n %||% 20))
  if (!is.finite(top_n) || is.na(top_n) || top_n < 1) top_n <- 20
  d <- enrichment_df[order(enrichment_df$padj, -enrichment_df$observed_TE_count, na.last = TRUE), , drop = FALSE]
  d <- head(d, top_n)
  d$neg_log10_padj <- -log10(pmax(d$padj, .Machine$double.xmin))
  # d$Significant <- ifelse(!is.na(d$padj) & d$padj < padj_cutoff, "FDR < 0.05", "Not significant")
  max_fdr <- max(d$neg_log10_padj, na.rm = TRUE)
  d$TE_family <- factor(d$TE_family, levels = rev(d$TE_family))
  d <- dplyr::filter(d, neg_log10_padj > (-log10(padj_cutoff)))
  if (nrow(d) == 0) return(NULL)
  fdr_breaks <- unique(round(c(-log10(padj_cutoff), max_fdr), 2))
  fdr_breaks <- fdr_breaks[is.finite(fdr_breaks)]
  if (length(fdr_breaks) == 0) fdr_breaks <- NULL
  fdr_labels <- if (is.null(fdr_breaks)) ggplot2::waiver() else fdr_breaks
  ggplot2::ggplot(d, ggplot2::aes(x = log2_enrichment, y = TE_family)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, color = "grey55") +
    ggplot2::geom_point(ggplot2::aes(size = observed_TE_count, color = neg_log10_padj), # , shape = Significant),
    alpha = 0.9) +
    ggplot2::scale_color_gradient(low = "#cfcfcf", high = "#e6ac6a", name = "-log10(FDR)", breaks = fdr_breaks, labels = fdr_labels) +
    ggplot2::scale_size_continuous(
      name = "Observed TEs",
      breaks = pretty(d$observed_TE_count, n = 2)
    ) +
    # ggplot2::scale_shape_manual(values = c("FDR < 0.05" = 16, "Not significant" = 1), name = NULL) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(
      x = "log2 enrichment",
      y = NULL,
      size = "Observed TEs",
      title = paste0("TE family vs ", unique(d$background)[1])
    # # ) +
    # # ggplot2::guides(
    # # color = ggplot2::guide_colorbar(barheight = grid::unit(35, "pt"), barwidth = grid::unit(15, "pt")),
    # #   size = ggplot2::guide_legend(keyheight = grid::unit(10, "pt"), override.aes = list(alpha = 0.9)),
    # #   shape = ggplot2::guide_legend(keyheight = grid::unit(10, "pt"))
    # # ) +
    # # ggplot2::theme(
    # #   legend.key.height = grid::unit(10, "pt"),
    # #   legend.key.width = grid::unit(10, "pt"),
    # #   legend.spacing.y = grid::unit(1, "pt"),
    # #   legend.margin = ggplot2::margin(0, 0, 0, 0),
    # #   legend.box.spacing = grid::unit(2, "pt"),
    # #   legend.text = ggplot2::element_text(size = 9),
    # #   legend.title = ggplot2::element_text(size = 10)
    )
}

run_overlapped_te_analysis <- function(de_df, region = c("upstream", "downstream", "both", "gene_body"),
                                       flank_bp = 2000, direction = c("all", "up", "down"),
                                       alpha = 0.05, lfc_cutoff = 1,
                                       gene_ranges_file = DEFAULT_TAIR_GENE_RANGES_URL,
                                       te_file = DEFAULT_TAIR_TE_URL,
                                       include_tegs = TRUE, p_col = "padj") {
  region <- match.arg(region)
  direction <- match.arg(direction)
  if (is.null(de_df) || nrow(de_df) == 0) stop("DE table is empty.")
  # # de_source <- as.data.frame(de_df, check.names = FALSE)
  de <- standardize_de_table(
    de_df,
    merge_default_description = FALSE,
    keep_extra_cols = c("Symbol", "Short_description")
  )
  de$gene_id <- clean_tair_id(de$gene_id)
  # # source_gene_col <- first_existing_col(de_source, c("gene_id", "GeneID", "TAIR", "locus_tag"))
  # # source_annotation_cols <- intersect(c("Symbol", "Short_description"), names(de_source))
  # # if (!is.null(source_gene_col) && length(source_annotation_cols) > 0) {
  # #   source_ann <- de_source[, c(source_gene_col, source_annotation_cols), drop = FALSE]
  # #   names(source_ann)[names(source_ann) == source_gene_col] <- "gene_id"
  # #   source_ann$gene_id <- clean_tair_id(source_ann$gene_id)
  # #   source_ann <- source_ann[!duplicated(source_ann$gene_id), , drop = FALSE]
  # #   de <- merge(de, source_ann, by = "gene_id", all.x = TRUE, sort = FALSE)
  # # }
  # # missing_annotation_cols <- setdiff(c("Symbol", "Short_description"), names(de))
  # # if (length(missing_annotation_cols) > 0) {
  # #   de <- merge_with_description(de)
  # # }
  de <- classify_de(de, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  if (direction == "up") deg <- de[de$DE_class == "up", , drop = FALSE]
  if (direction == "down") deg <- de[de$DE_class == "down", , drop = FALSE]
  if (direction == "all") deg <- de[de$DE_class %in% c("up", "down"), , drop = FALSE]
  if (nrow(deg) == 0) stop("No DEGs match the selected direction and thresholds.")

  all_gene_ranges <- load_tair_gene_ranges(gene_ranges_file)
  if (!isTRUE(include_tegs) && "type" %in% names(all_gene_ranges)) {
    all_gene_ranges <- all_gene_ranges[tolower(trimws(as.character(all_gene_ranges$type))) != "transposable_element_gene", , drop = FALSE]
  }
  genes <- all_gene_ranges[all_gene_ranges$gene_id %in% unique(deg$gene_id), , drop = FALSE]
  if (nrow(genes) == 0) stop("No selected DEGs matched TAIR gene ranges.")
  te_ranges <- load_tair_te_ranges(te_file)
  windows <- make_gene_overlap_windows(genes, region = region, flank_bp = flank_bp)
  overlaps <- find_te_gene_range_overlaps(windows, te_ranges)
  if (nrow(overlaps) > 0) {
    overlaps <- overlaps[overlaps$gene_id %in% unique(deg$gene_id), , drop = FALSE]
    if (identical(region, "both")) {
      overlaps <- keep_genes_with_both_region_overlaps(overlaps)
    }
  }
  gene_table <- make_overlapped_te_gene_table(
    de, overlaps, alpha = alpha, lfc_cutoff = lfc_cutoff, direction = direction, p_col = p_col
  )
  family_counts <- make_overlapped_te_family_counts(overlaps)
  list(overlaps = overlaps, gene_table = gene_table, family_counts = family_counts,
       te_ranges = te_ranges, all_gene_ranges = all_gene_ranges,
       region = region, flank_bp = flank_bp, direction = direction)
}

.desc_cache <- NULL
.desc_cache_path <- NULL

normalize_annotation_table <- function(desc) {
  desc <- as.data.frame(desc, check.names = FALSE)
  gene_col <- first_existing_col(desc, c(
    "gene_id", "gene", "Gene", "GeneID", "Gene.ID", "TAIR", "locus_tag",
    "Locus", "id", "ID", "query", "input_id"
  ))
  if (is.null(gene_col)) {
    gene_col <- names(desc)[1]
  }
  names(desc)[names(desc) == gene_col] <- "gene_id"
  desc$gene_id <- clean_gene_id(desc$gene_id)
  desc$annotation_key <- gene_join_key(desc$gene_id)
  desc <- desc[!is.na(desc$annotation_key) & desc$annotation_key != "", , drop = FALSE]
  desc <- desc[!duplicated(desc$annotation_key), , drop = FALSE]
  desc
}

annotation_id_lookup_columns <- function(desc) {
  if (is.null(desc) || ncol(desc) == 0) return(character())
  id_patterns <- paste(c(
    "^gene_id$",
    "gene.?id",
    "refseq",
    "genbank",
    "locus",
    "tag",
    "protein.?id",
    "transcript.?id",
    "uniprot",
    "geneid",
    "entrez",
    "ensembl",
    "alias",
    "symbol"
  ), collapse = "|")
  cols <- names(desc)[grepl(id_patterns, names(desc), ignore.case = TRUE)]
  setdiff(unique(c("gene_id", cols)), "annotation_key")
}

make_annotation_lookup <- function(desc, id_cols = NULL) {
  desc <- normalize_annotation_table(desc)
  if (is.null(id_cols)) id_cols <- annotation_id_lookup_columns(desc)
  id_cols <- intersect(id_cols, names(desc))
  if (!length(id_cols)) id_cols <- "gene_id"

  rows <- lapply(id_cols, function(col) {
    values <- as.character(desc[[col]])
    values[is.na(values)] <- ""
    pieces <- strsplit(values, "[;,|[:space:]]+")
    keys <- unlist(pieces, use.names = FALSE)
    idx <- rep(seq_len(nrow(desc)), lengths(pieces))
    keys <- trimws(keys)
    keep <- !is.na(keys) & nzchar(keys) & keys != "-"
    if (!any(keep)) return(NULL)
    data.frame(
      lookup_key = gene_join_key(keys[keep]),
      annotation_key = desc$annotation_key[idx[keep]],
      annotation_gene_id = desc$gene_id[idx[keep]],
      annotation_id_source_col = col,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  if (is.null(out) || nrow(out) == 0) {
    return(data.frame(
      lookup_key = character(),
      annotation_key = character(),
      annotation_gene_id = character(),
      annotation_id_source_col = character()
    ))
  }
  out <- out[!is.na(out$lookup_key) & out$lookup_key != "", , drop = FALSE]
  out <- out[!duplicated(out$lookup_key), , drop = FALSE]
  rownames(out) <- NULL
  out
}

load_description_file <- function(
    path = DEFAULT_ARABIDOPSIS_DESCRIPTION_URL
) {
  if (!is.null(.desc_cache) && identical(.desc_cache_path, path)) return(.desc_cache)
  if (!is_remote_path(path) && !file.exists(path)) {
    message("Description file not found: ", path, " — skipping annotation merge.")
    return(NULL)
  }
  tryCatch({
    desc <- normalize_annotation_table(read_any_table(path))
    .desc_cache <<- desc
    .desc_cache_path <<- path
    desc
  }, error = function(e) {
    message("Could not load description file: ", e$message)
    NULL
  })
}

# Left-join DE table with description file.
# Adds annotation columns (GO terms, Symbol, KEGG, etc.) that are NOT already present.
merge_with_description <- function(de_df, desc = NULL, replace_gene_id = FALSE) {
  if (is.null(desc)) desc <- load_description_file()
  if (is.null(desc)) return(de_df)
  desc <- normalize_annotation_table(desc)
  de_df$.original_gene_id_for_annotation <- as.character(de_df$gene_id)
  de_df$annotation_key <- gene_join_key(de_df$.original_gene_id_for_annotation)
  if (isTRUE(replace_gene_id)) {
    de_df$.annotation_lookup_row <- seq_len(nrow(de_df))
    lookup <- make_annotation_lookup(desc)
    de_df <- merge(
      de_df,
      lookup[, c("lookup_key", "annotation_key", "annotation_gene_id", "annotation_id_source_col"), drop = FALSE],
      by.x = "annotation_key",
      by.y = "lookup_key",
      all.x = TRUE,
      sort = FALSE,
      suffixes = c("", ".matched")
    )
    de_df <- de_df[order(de_df$.annotation_lookup_row), , drop = FALSE]
    de_df$.annotation_lookup_row <- NULL
    de_df$annotation_key <- ifelse(
      !is.na(de_df$annotation_key.matched) & de_df$annotation_key.matched != "",
      de_df$annotation_key.matched,
      de_df$annotation_key
    )
    de_df$annotation_key.matched <- NULL
  }
  new_cols <- setdiff(names(desc), c(names(de_df), "gene_id", "annotation_key"))
  if (length(new_cols) == 0) {
    if (isTRUE(replace_gene_id) && "annotation_gene_id" %in% names(de_df)) {
      if (!"original_gene_id" %in% names(de_df)) de_df$original_gene_id <- de_df$.original_gene_id_for_annotation
      replace_hit <- !is.na(de_df$annotation_gene_id) & de_df$annotation_gene_id != ""
      de_df$gene_id[replace_hit] <- de_df$annotation_gene_id[replace_hit]
      de_df$annotation_gene_id <- NULL
    }
    de_df$.original_gene_id_for_annotation <- NULL
    de_df$annotation_key <- NULL
    return(de_df)
  }
  desc_sub <- desc[, c("annotation_key", new_cols), drop = FALSE]
  de_df$annotation_row <- seq_len(nrow(de_df))
  merged <- merge(de_df, desc_sub, by = "annotation_key", all.x = TRUE, sort = FALSE)
  merged <- merged[order(merged$annotation_row), , drop = FALSE]
  if (isTRUE(replace_gene_id) && "annotation_gene_id" %in% names(merged)) {
    if (!"original_gene_id" %in% names(merged)) merged$original_gene_id <- merged$.original_gene_id_for_annotation
    replace_hit <- !is.na(merged$annotation_gene_id) & merged$annotation_gene_id != ""
    merged$gene_id[replace_hit] <- merged$annotation_gene_id[replace_hit]
    merged$annotation_gene_id <- NULL
    merged$annotation_id_source_col <- NULL
  }
  merged$annotation_key <- NULL
  merged$annotation_row <- NULL
  merged$.original_gene_id_for_annotation <- NULL
  rownames(merged) <- NULL
  merged
}

standardize_de_table <- function(df, description_df = NULL, merge_default_description = TRUE, keep_extra_cols = character()) {
  df <- as.data.frame(df, check.names = FALSE)

  gene_col <- first_existing_col(df, c("gene_id", "GeneID", "TAIR", "locus_tag"))
  lfc_col  <- first_existing_col(df, c("log2FoldChange", "log2FC", "logFC", "LFC", "fold_change_log2"))
  padj_col <- first_existing_col(df, c("padj", "FDR", "adj.P.Val", "p.adjust", "p_adj"))
  p_col    <- first_existing_col(df, c("pValue", "pvalue", "p.value", "P.Value", "pval"))
  base_col <- first_existing_col(df, c("baseMean", "mean", "meanExpression", "MeanExpression"))

  if (is.null(gene_col) || is.null(lfc_col) || is.null(padj_col)) {
    if (ncol(df) >= 3) {
      names(df)[1:3] <- c("gene_id", "log2FoldChange", "padj")
      gene_col <- "gene_id"
      lfc_col  <- "log2FoldChange"
      padj_col <- "padj"
    } else {
      stop("Could not find required columns and the input has fewer than 3 columns.")
    }
  }

  if (gene_col != "gene_id") names(df)[names(df) == gene_col] <- "gene_id"
  if (lfc_col != "log2FoldChange") names(df)[names(df) == lfc_col] <- "log2FoldChange"
  if (padj_col != "padj") names(df)[names(df) == padj_col] <- "padj"
  if (!is.null(p_col) && p_col != "pValue") names(df)[names(df) == p_col] <- "pValue"
  if (!is.null(base_col) && base_col != "baseMean") names(df)[names(df) == base_col] <- "baseMean"

  # Drop heavy extra columns from uploaded CSVs to save memory
  keep_cols <- c("gene_id", "log2FoldChange", "padj", "pValue", "baseMean", keep_extra_cols)
  df <- df[, intersect(keep_cols, names(df)), drop = FALSE]

  df$gene_id <- clean_gene_id(df$gene_id)
  df$log2FoldChange <- suppressWarnings(as.numeric(df$log2FoldChange))
  df$padj <- as_numeric_p(df$padj)
  if (!"pValue" %in% names(df)) df$pValue <- df$padj
  df$pValue <- as_numeric_p(df$pValue)
  if ("baseMean" %in% names(df)) df$baseMean <- suppressWarnings(as.numeric(df$baseMean))
  df <- df[!is.na(df$gene_id) & df$gene_id != "", , drop = FALSE]
  # Merge with selected description file to add GO terms, Symbol, KEGG, etc.
  if (!is.null(description_df)) {
    df <- merge_with_description(df, description_df)
  } else if (isTRUE(merge_default_description)) {
    df <- merge_with_description(df)
  }
  attr(df, "has_raw_p_values") <- !is.null(p_col)
  df
}

gene_p_values <- function(df, p_col = "padj") {
  df[[p_col]] %||% rep(NA_real_, nrow(df))
}

gene_p_value_label <- function(p_col) {
  if (identical(p_col, "pValue")) "Raw p-value" else "Adjusted p-value"
}

classify_de <- function(df, alpha = 0.05, lfc_cutoff = 1, p_col = "padj") {
  if (nrow(df) == 0) {
    df$DE_class <- character(0)
    return(df)
  }
  p <- gene_p_values(df, p_col)
  significant <- !is.na(p) & p < alpha & !is.na(df$log2FoldChange)
  df$DE_class <- "not_significant"
  df$DE_class[significant & df$log2FoldChange >= lfc_cutoff] <- "up"
  df$DE_class[significant & df$log2FoldChange <= -lfc_cutoff] <- "down"
  df
}

plot_theme_choice <- function(plot_theme = "classic", base_size = 12, font_family = "serif") {
  if (is.null(plot_theme) || !nzchar(plot_theme)) plot_theme <- "classic"
  if (is.null(font_family) || !nzchar(font_family)) font_family <- "serif"
  switch(tolower(plot_theme),
    bw = ggplot2::theme_bw(base_size = base_size, base_family = font_family),
    minimal = ggplot2::theme_minimal(base_size = base_size, base_family = font_family),
    linedraw = ggplot2::theme_linedraw(base_size = base_size, base_family = font_family),
    light = ggplot2::theme_light(base_size = base_size, base_family = font_family),
    gray = ggplot2::theme_gray(base_size = base_size, base_family = font_family),
    dark = ggplot2::theme_dark(base_size = base_size, base_family = font_family),
    void = ggplot2::theme_void(base_size = base_size, base_family = font_family),
    classic = ggplot2::theme_classic(base_size = base_size, base_family = font_family),
    ggplot2::theme_classic(base_size = base_size, base_family = font_family)
  )
}

make_volcano_plot <- function(df, alpha = 0.05, lfc_cutoff = 1, title = "Volcano plot",
                              point_size = 1, point_alpha = 0.65,
                              color_up = "#B2182B", color_down = "#2166AC", color_ns = "grey70",
                              plot_theme = "classic", font_family = "serif", p_col = "padj") {
  df <- classify_de(df, alpha, lfc_cutoff, p_col = p_col)
  df$neg_log10_p <- -log10(pmax(gene_p_values(df, p_col), .Machine$double.xmin))
  ggplot2::ggplot(df, ggplot2::aes(x = log2FoldChange, y = neg_log10_p, color = DE_class)) +
    ggplot2::geom_point(alpha = point_alpha, size = point_size) +
    ggplot2::geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = "dashed", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = -log10(alpha), linetype = "dashed", linewidth = 0.3) +
    ggplot2::scale_color_manual(values = c(up = color_up, down = color_down, not_significant = color_ns)) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(x = "log2 fold change", y = paste("-log10", tolower(gene_p_value_label(p_col))), color = "Class", title = title)
}

make_ma_plot <- function(df, alpha = 0.05, lfc_cutoff = 1, title = "MA plot",
                         point_size = 1, point_alpha = 0.65,
                         color_up = "#B2182B", color_down = "#2166AC", color_ns = "grey70",
                         plot_theme = "classic", font_family = "serif", p_col = "padj") {
  if (!"baseMean" %in% names(df)) {
    stop("A true MA plot requires a baseMean/mean-expression column. It is available after running DESeq2 from RSEM files, or in uploaded CSVs that include baseMean.")
  }
  df <- df[!is.na(df$baseMean) & df$baseMean > 0, , drop = FALSE]
  df <- classify_de(df, alpha, lfc_cutoff, p_col = p_col)
  ns_df <- df[df$DE_class == "not_significant", , drop = FALSE]
  sig_df <- df[df$DE_class %in% c("up", "down"), , drop = FALSE]
  ggplot2::ggplot(df, ggplot2::aes(x = baseMean, y = log2FoldChange, color = DE_class)) +
    ggplot2::geom_point(data = ns_df, alpha = point_alpha, size = point_size) +
    ggplot2::geom_point(data = sig_df, alpha = point_alpha, size = point_size) +
    ggplot2::geom_hline(yintercept = c(-lfc_cutoff, 0, lfc_cutoff), linetype = c("dashed", "solid", "dashed"), linewidth = 0.3) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_color_manual(values = c(up = color_up, down = color_down, not_significant = color_ns)) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(x = "Mean of normalized counts", y = "log2 fold change", color = "Class", title = title)
}

make_gene_norm_counts_boxplot <- function(norm_counts, coldata, gene_id,
                                          treatment = NULL, control = NULL,
                                          plot_theme = "classic", font_family = "serif",
                                          color_trnt = "#ac783e", color_ctrl = "#505050",
                                          point_size = 2.4, point_alpha = 0.88,
                                          jitter_width = 0.12, box_width = 0.55,
                                          box_alpha = 0.28) {
  if (is.null(norm_counts) || is.null(coldata)) stop("Normalized counts and colData are required.")
  if (!"gene_id" %in% names(norm_counts)) stop("Normalized counts table is missing gene_id.")
  if (!all(c("sample_id", "condition") %in% names(coldata))) stop("colData must include sample_id and condition.")

  gene_key <- clean_gene_id(gene_id)
  gene_match <- clean_gene_id(norm_counts$gene_id) == gene_key
  if (!any(gene_match, na.rm = TRUE)) {
    gene_match <- gene_join_key(norm_counts$gene_id) == gene_join_key(gene_id)
  }
  if (!any(gene_match, na.rm = TRUE)) stop("Gene was not found in the normalized counts table: ", gene_id)

  cd <- as.data.frame(coldata, check.names = FALSE)
  groups <- c(control, treatment)
  groups <- groups[!is.na(groups) & nzchar(groups)]
  groups <- unique(groups)
  if (length(groups) > 0) {
    cd <- cd[as.character(cd$condition) %in% groups, , drop = FALSE]
    cd$condition <- factor(as.character(cd$condition), levels = groups)
  }

  sample_cols <- as.character(cd$sample_id)
  sample_cols <- sample_cols[sample_cols %in% names(norm_counts)]
  if (length(sample_cols) == 0) stop("No selected samples were found in the normalized counts table.")

  counts <- as.numeric(norm_counts[which(gene_match)[1], sample_cols, drop = TRUE])
  plot_df <- data.frame(
    sample_id = sample_cols,
    normalized_count = counts,
    stringsAsFactors = FALSE
  )
  plot_df <- merge(plot_df, cd, by = "sample_id", all.x = TRUE, sort = FALSE)
  plot_df <- plot_df[!is.na(plot_df$condition) & !is.na(plot_df$normalized_count), , drop = FALSE]
  if (nrow(plot_df) == 0) stop("No plottable normalized counts for this gene and comparison.")

  plot_df$plot_count <- plot_df$normalized_count
  condition_levels <- levels(factor(plot_df$condition))
  cols <- if (length(condition_levels) == 2) c(color_ctrl, color_trnt) else pca_palette_values(length(condition_levels), "set2")
  names(cols) <- condition_levels

  ggplot2::ggplot(plot_df, ggplot2::aes(x = condition, y = plot_count)) +
    ggplot2::geom_boxplot(width = box_width, alpha = box_alpha, outlier.shape = NA) +
    ggplot2::geom_jitter(width = jitter_width, height = 0, size = point_size, alpha = point_alpha, ggplot2::aes(color = condition)) +
    ggplot2::scale_color_manual(values = cols, guide = "none") +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(size = 14, face = "bold"),
      axis.title.y = ggplot2::element_text(size = 13),
    ) +
    ggplot2::labs(
      title = gene_id,
      x = NULL,
      y = "Normalized count\n"
    )
}

pca_palette_values <- function(n, palette = "default") {
  if (is.null(palette) || !nzchar(palette) || palette == "default") return(NULL)
  if (n <= 0) return(character())
  if (identical(tolower(palette), "rainbow")) return(grDevices::rainbow(n))
  base_cols <- switch(tolower(palette),
    okabe_ito = c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000"),
    set1 = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF", "#999999"),
    set2 = c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3"),
    dark2 = c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#666666"),
    paired = c("#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00", "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928"),
    tableau = c("#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F", "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC"),
    viridis = c("#440154", "#414487", "#2A788E", "#22A884", "#7AD151", "#FDE725"),
    plasma = c("#0D0887", "#7E03A8", "#CC4778", "#F89540", "#F0F921"),
    pastel = c("#B3E2CD", "#FDCDAC", "#CBD5E8", "#F4CAE4", "#E6F5C9", "#FFF2AE", "#F1E2CC", "#CCCCCC"),
    NULL
  )
  if (is.null(base_cols)) return(NULL)
  if (n <= length(base_cols)) return(base_cols[seq_len(n)])
  grDevices::colorRampPalette(base_cols)(n)
}

make_pca_plot <- function(pca_df, title = "PCA", point_size = 3.2, point_alpha = 0.9,
                          show_labels = TRUE, conditions = NULL,
                          plot_theme = "classic", font_family = "serif",
                          color_palette = "default") {
  req_cols <- c("PC1", "PC2", "condition", "name")
  if (!all(req_cols %in% names(pca_df))) stop("PCA table is missing required columns.")
  # Filter to selected conditions if provided
  if (!is.null(conditions) && length(conditions) > 0) {
    pca_df <- pca_df[pca_df$condition %in% conditions, , drop = FALSE]
  }
  if (nrow(pca_df) == 0) stop("No samples match the selected conditions.")
  # Use sample_label for display if available, otherwise fall back to name
  label_col <- if ("sample_label" %in% names(pca_df) && !all(is.na(pca_df$sample_label))) "sample_label" else "name"
  pca_df$display_label <- pca_df[[label_col]]
  pc1lab <- if ("percentVar1" %in% names(pca_df)) paste0("PC1: ", unique(pca_df$percentVar1)[1], "% variance") else "PC1"
  pc2lab <- if ("percentVar2" %in% names(pca_df)) paste0("PC2: ", unique(pca_df$percentVar2)[1], "% variance") else "PC2"
  p <- ggplot2::ggplot(pca_df, ggplot2::aes(x = PC1, y = PC2, color = condition, label = display_label)) +
    ggplot2::geom_hline(yintercept = 0, color = "grey70", linetype = "dashed", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, color = "grey70", linetype = "dashed", linewidth = 0.3) +
    ggplot2::geom_point(size = point_size, alpha = point_alpha)
  condition_levels <- unique(as.character(pca_df$condition))
  palette_values <- pca_palette_values(length(condition_levels), color_palette)
  if (!is.null(palette_values)) {
    names(palette_values) <- condition_levels
    p <- p + ggplot2::scale_color_manual(values = palette_values)
  }
  if (isTRUE(show_labels)) {
    p <- p + ggrepel::geom_text_repel(size = 3, show.legend = FALSE, max.overlaps = 30)
  }
  p +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(x = pc1lab, y = pc2lab, color = "Condition", title = title)
}

normalize_coldata <- function(coldata, sample_col = NULL, condition_col = NULL, label_col = NULL) {
  coldata <- as.data.frame(coldata, check.names = FALSE)
  if (is.null(sample_col)) {
    sample_candidates <- seq_len(min(2, ncol(coldata)))
    sample_is_unique <- vapply(sample_candidates, function(i) {
      vals <- trimws(as.character(coldata[[i]]))
      vals <- vals[!is.na(vals) & nzchar(vals)]
      length(vals) == nrow(coldata) && !anyDuplicated(vals)
    }, logical(1))
    sample_col <- names(coldata)[sample_candidates[sample_is_unique][1]]
  }
  if (is.null(condition_col)) {
    condition_candidates <- seq_len(min(3, ncol(coldata)))
    condition_is_group <- vapply(condition_candidates, function(i) {
      vals <- trimws(as.character(coldata[[i]]))
      vals <- vals[!is.na(vals) & nzchar(vals)]
      length(vals) == nrow(coldata) && anyDuplicated(vals) > 0
    }, logical(1))
    condition_col <- names(coldata)[condition_candidates[condition_is_group][1]]
  }
  if (is.null(label_col)) {
    label_candidates <- if (ncol(coldata) >= 2) 2:min(4, ncol(coldata)) else integer()
    if (length(label_candidates) > 0) {
      label_candidates <- label_candidates[!names(coldata)[label_candidates] %in% c(sample_col, condition_col)]
      label_is_unique <- vapply(label_candidates, function(i) {
        vals <- trimws(as.character(coldata[[i]]))
        vals <- vals[!is.na(vals) & nzchar(vals)]
        length(vals) == nrow(coldata) && !anyDuplicated(vals)
      }, logical(1))
      label_col <- names(coldata)[label_candidates[label_is_unique][1]]
    }
  }
  if (is.null(sample_col) || is.na(sample_col)) {
    stop("Could not find a sample/file column in colData. It must be column 1 or 2 and contain unique non-empty values.")
  }
  if (is.null(condition_col) || is.na(condition_col)) {
    stop("Could not find a condition/group column in colData. It must be column 1, 2, or 3 and contain repeated non-empty group values.")
  }
  out <- data.frame(
    sample_id = as.character(coldata[[sample_col]]),
    condition = as.character(coldata[[condition_col]]),
    stringsAsFactors = FALSE
  )
  if (!is.null(label_col) && !is.na(label_col) && label_col %in% names(coldata)) {
    out$sample_label <- as.character(coldata[[label_col]])
  } else {
    out$sample_label <- out$sample_id
  }
  used_cols <- unique(c(sample_col, condition_col, label_col))
  used_cols <- used_cols[!is.na(used_cols) & used_cols %in% names(coldata)]
  extra_cols <- setdiff(names(coldata), used_cols)
  extra_cols <- setdiff(extra_cols, names(out))
  if (length(extra_cols) > 0) {
    out <- cbind(out, coldata[, extra_cols, drop = FALSE])
  }
  out$sample_id <- sub("\\.(genes|isoforms)\\.results$", "", out$sample_id)
  out$sample_id <- basename(out$sample_id)
  out <- out[!is.na(out$sample_id) & out$sample_id != "", , drop = FALSE]
  out
}

scan_rsem_files <- function(folder, transcript_level = FALSE) {
  if (is.null(folder) || !dir.exists(folder)) return(data.frame())
  suffix <- if (isTRUE(transcript_level)) "isoforms" else "genes"
  pattern <- paste0("\\.", suffix, "\\.results$")
  files <- list.files(folder, pattern = pattern, full.names = TRUE)

  if (!length(files)) return(data.frame())

  sample_ids <- sub("\\.(genes|isoforms)\\.results$", "", basename(files))
  data.frame(
    sample_id = sample_ids,
    condition = "condition_1",
    sample_label = sample_ids,
    file = files,
    stringsAsFactors = FALSE
  )
}

scan_tximport_quant_files <- function(folder, quant_type = c("rsem", "salmon", "kallisto"),
                                      rsem_tx_ids = FALSE) {
  quant_type <- match.arg(quant_type)
  if (identical(quant_type, "rsem")) return(scan_rsem_files(folder, transcript_level = rsem_tx_ids))
  if (is.null(folder) || !dir.exists(folder)) return(data.frame())

  pattern <- switch(
    quant_type,
    salmon = "quant\\.sf$",
    kallisto = "abundance\\.tsv$"
  )
  files <- list.files(folder, pattern = pattern, full.names = TRUE, recursive = TRUE)
  if (!length(files)) return(data.frame())
  sample_ids <- basename(dirname(files))
  duplicated_ids <- duplicated(sample_ids) | duplicated(sample_ids, fromLast = TRUE)
  sample_ids[duplicated_ids] <- tools::file_path_sans_ext(basename(files[duplicated_ids]))
  data.frame(
    sample_id = sample_ids,
    condition = "condition_1",
    sample_label = sample_ids,
    file = files,
    stringsAsFactors = FALSE
  )
}

read_tx2gene_table <- function(path, header = TRUE) {
  if (is.null(path) || !file.exists(path)) stop("A tx2gene table is required for transcript-level quantification input.")
  delimiter <- detect_table_delimiter(path)
  if (is.null(delimiter)) stop("Could not detect the tx2gene table delimiter.")
  if (requireNamespace("readr", quietly = TRUE)) {
    tx2gene <- read_delimited_table(path, delimiter, header = header)
  } else {
    tx2gene <- utils::read.table(
      path,
      header = isTRUE(header),
      sep = delimiter,
      check.names = FALSE,
      quote = intToUtf8(34),
      comment.char = "",
      stringsAsFactors = FALSE
    )
  }
  tx2gene <- as.data.frame(tx2gene, check.names = FALSE)
  if (ncol(tx2gene) < 2) stop("tx2gene table must contain at least two columns: transcript ID and gene ID.")
  tx2gene <- tx2gene[, 1:2, drop = FALSE]
  names(tx2gene) <- c("TXNAME", "GENEID")
  tx2gene$TXNAME <- trimws(as.character(tx2gene$TXNAME))
  tx2gene$GENEID <- trimws(as.character(tx2gene$GENEID))
  tx2gene <- tx2gene[!is.na(tx2gene$TXNAME) & nzchar(tx2gene$TXNAME) &
                       !is.na(tx2gene$GENEID) & nzchar(tx2gene$GENEID), , drop = FALSE]
  tx2gene <- tx2gene[!duplicated(tx2gene$TXNAME), , drop = FALSE]
  if (nrow(tx2gene) == 0) stop("tx2gene table has no usable transcript-to-gene mappings.")
  tx2gene
}

extract_rsem_isoform_tx2gene <- function(files) {
  files <- unique(as.character(files))
  files <- files[!is.na(files) & nzchar(files)]
  if (!length(files)) stop("No RSEM isoform result files were provided.")

  missing_files <- files[!file.exists(files)]
  if (length(missing_files)) {
    stop("RSEM isoform result file was not found: ", basename(missing_files[1]))
  }

  mappings <- lapply(files, function(path) {
    tab <- utils::read.delim(
      path,
      header = TRUE,
      sep = "	",
      check.names = FALSE,
      quote = "",
      comment.char = "",
      stringsAsFactors = FALSE
    )
    names(tab) <- sub("^﻿", "", names(tab))
    required <- c("transcript_id", "gene_id")
    missing <- setdiff(required, names(tab))
    if (length(missing)) {
      stop(
        basename(path), " is missing required column", if (length(missing) > 1) "s: " else ": ",
        paste(missing, collapse = ", ")
      )
    }

    out <- data.frame(
      TXNAME = trimws(as.character(tab$transcript_id)),
      GENEID = trimws(as.character(tab$gene_id)),
      stringsAsFactors = FALSE
    )
    out <- out[
      !is.na(out$TXNAME) & nzchar(out$TXNAME) &
        !is.na(out$GENEID) & nzchar(out$GENEID),
      ,
      drop = FALSE
    ]
    if (!nrow(out)) {
      stop(basename(path), " contains no usable transcript_id/gene_id mappings.")
    }
    out
  })

  combined <- unique(do.call(rbind, mappings))
  genes_per_transcript <- vapply(
    split(combined$GENEID, combined$TXNAME),
    function(x) length(unique(x)),
    integer(1)
  )
  conflicts <- names(genes_per_transcript)[genes_per_transcript > 1]
  if (length(conflicts)) {
    examples <- paste(head(conflicts, 5), collapse = ", ")
    stop(
      length(conflicts), " transcript", if (length(conflicts) == 1) " maps" else "s map",
      " to more than one gene across the RSEM files",
      if (nzchar(examples)) paste0(" (for example: ", examples, ")") else "",
      ". Use a manual tx2gene mapping to resolve the conflicts."
    )
  }

  combined <- combined[!duplicated(combined$TXNAME), , drop = FALSE]
  rownames(combined) <- NULL
  attr(combined, "files_checked") <- length(files)
  combined
}

clean_featurecounts_sample_names <- function(x) {
  x <- basename(as.character(x))
  x <- sub("\\.sorted\\.bam$", "", x, ignore.case = TRUE)
  x <- sub("\\.bam$", "", x, ignore.case = TRUE)
  x
}

read_featurecounts_count_matrix <- function(path) {
  fc <- utils::read.delim(path, comment.char = "#", check.names = FALSE)
  if (nrow(fc) == 0) stop("featureCounts file has no rows.")
  gene_col <- first_existing_col(fc, c("Geneid", "gene_id", "GeneID", "gene"))
  if (is.null(gene_col)) gene_col <- names(fc)[1]
  count_anchor <- first_existing_col(fc, c("gene_biotype", "Length"))
  if (is.null(count_anchor)) {
    stop("Could not find gene_biotype or Length column in the featureCounts file.")
  }
  count_start <- match(count_anchor, names(fc)) + 1
  if (is.na(count_start) || count_start > ncol(fc)) {
    stop("No sample count columns were found after ", count_anchor, ".")
  }
  count_mat <- fc[, count_start:ncol(fc), drop = FALSE]
  colnames(count_mat) <- clean_featurecounts_sample_names(colnames(count_mat))
  count_mat <- as.matrix(count_mat)
  suppressWarnings(storage.mode(count_mat) <- "numeric")
  if (anyNA(count_mat)) stop("featureCounts sample columns contain non-numeric values.")
  count_mat <- round(count_mat)
  storage.mode(count_mat) <- "integer"
  rownames(count_mat) <- clean_gene_id(fc[[gene_col]])
  keep <- !is.na(rownames(count_mat)) & nzchar(rownames(count_mat))
  count_mat <- count_mat[keep, , drop = FALSE]
  if (nrow(count_mat) == 0 || ncol(count_mat) == 0) stop("No usable count matrix could be extracted from featureCounts.")
  if (anyDuplicated(rownames(count_mat))) {
    count_mat <- rowsum(count_mat, group = rownames(count_mat), reorder = FALSE)
    storage.mode(count_mat) <- "integer"
  }
  count_mat
}

read_count_matrix_file <- function(path) {
  tbl <- read_any_table(path, source_name = basename(path))
  tbl <- as.data.frame(tbl, check.names = FALSE)
  if (ncol(tbl) < 2) stop("Count matrix must contain a gene ID column and at least one sample count column.")

  gene_ids <- clean_gene_id(tbl[[1]])
  count_df <- tbl[, -1, drop = FALSE]
  if (any(!nzchar(names(count_df)))) stop("All sample count columns must have names.")
  count_mat <- as.matrix(count_df)
  suppressWarnings(storage.mode(count_mat) <- "numeric")
  if (anyNA(count_mat)) stop("Count matrix sample columns contain non-numeric values.")
  count_mat <- round(count_mat)
  storage.mode(count_mat) <- "integer"
  rownames(count_mat) <- gene_ids
  keep <- !is.na(rownames(count_mat)) & nzchar(rownames(count_mat))
  count_mat <- count_mat[keep, , drop = FALSE]
  if (nrow(count_mat) == 0 || ncol(count_mat) == 0) stop("No usable count matrix could be extracted.")
  if (anyDuplicated(rownames(count_mat))) {
    count_mat <- rowsum(count_mat, group = rownames(count_mat), reorder = FALSE)
    storage.mode(count_mat) <- "integer"
  }
  count_mat
}

scan_count_matrix_file <- function(path) {
  count_mat <- read_count_matrix_file(path)
  data.frame(
    sample_id = colnames(count_mat),
    condition = "condition_1",
    sample_label = colnames(count_mat),
    stringsAsFactors = FALSE
  )
}

scan_featurecounts_file <- function(path) {
  if (is.null(path) || !file.exists(path)) return(data.frame())
  count_mat <- read_featurecounts_count_matrix(path)
  data.frame(
    sample_id = colnames(count_mat),
    condition = "condition_1",
    sample_label = colnames(count_mat),
    stringsAsFactors = FALSE
  )
}

prepare_expression_heatmap <- function(vst_counts, de_table, coldata = NULL,
    gene_mode = c("variable", "significant"), transform = c("vst", "zscore"),
    top_n = 50, alpha = 0.05, lfc_cutoff = 1, p_col = "padj") {
  gene_mode <- match.arg(gene_mode); transform <- match.arg(transform)
  if (is.null(vst_counts) || !"gene_id" %in% names(vst_counts)) stop("Expression heatmap requires a completed DESeq2 count-data analysis.")
  sample_cols <- setdiff(names(vst_counts), "gene_id")
  if (!is.null(coldata) && all(c("sample_id", "condition") %in% names(coldata))) sample_cols <- as.character(coldata$sample_id[coldata$sample_id %in% sample_cols])
  if (length(sample_cols) < 2) stop("At least two expression samples are required for a heatmap.")
  mat <- as.matrix(vst_counts[, sample_cols, drop = FALSE]); storage.mode(mat) <- "numeric"
  rownames(mat) <- clean_gene_id(vst_counts$gene_id)
  mat <- mat[rowSums(is.finite(mat)) == ncol(mat), , drop = FALSE]
  if (!nrow(mat)) stop("No finite expression values are available for the heatmap.")
  top_n <- max(1L, as.integer(top_n %||% 50L))
  if (gene_mode == "variable") {
    gene_var <- apply(mat, 1, stats::var, na.rm = TRUE)
    gene_ids <- names(sort(gene_var, decreasing = TRUE))[seq_len(min(top_n, length(gene_var)))]
  } else {
    if (is.null(de_table) || !"gene_id" %in% names(de_table)) stop("A DE results table is required for this gene selection.")
    match_col <- if ("original_gene_id" %in% names(de_table)) "original_gene_id" else "gene_id"
    de_ids <- clean_gene_id(de_table[[match_col]])
    p <- gene_p_values(de_table, p_col)
    keep <- is.finite(p) & p <= alpha & is.finite(de_table$log2FoldChange) & abs(de_table$log2FoldChange) >= lfc_cutoff
    ord <- order(p[keep], -abs(de_table$log2FoldChange[keep]), na.last = TRUE)
    gene_ids <- head(unique(de_ids[keep][ord]), top_n)
  }
  gene_ids <- unique(gene_ids[nzchar(gene_ids) & gene_ids %in% rownames(mat)])
  if (!length(gene_ids)) stop("No genes matched the current heatmap selection.")
  mat <- mat[gene_ids, , drop = FALSE]; display_labels <- gene_ids
  if (!is.null(de_table) && "gene_id" %in% names(de_table)) {
    match_col <- if ("original_gene_id" %in% names(de_table)) "original_gene_id" else "gene_id"
    label_idx <- match(gene_ids, clean_gene_id(de_table[[match_col]]))
    mapped_ids <- as.character(de_table$gene_id[label_idx])
    usable_ids <- !is.na(mapped_ids) & nzchar(trimws(mapped_ids)); display_labels[usable_ids] <- mapped_ids[usable_ids]
    symbol_col <- first_existing_col(de_table, c("Symbol", "symbol", "gene_symbol", "Gene.symbol", "Gene_Symbol", "geneSymbol", "GENE_SYMBOL"))
    if (!is.null(symbol_col)) {
      symbols <- trimws(as.character(de_table[[symbol_col]][label_idx]))
      usable_symbols <- !is.na(symbols) & nzchar(symbols) & !symbols %in% c("-", ".", "NA", "N/A")
      display_labels[usable_symbols] <- symbols[usable_symbols]
      duplicated_symbols <- usable_symbols & (duplicated(display_labels) | duplicated(display_labels, fromLast = TRUE))
      display_labels[duplicated_symbols] <- paste0(display_labels[duplicated_symbols], " (", gene_ids[duplicated_symbols], ")")
    }
  }
  rownames(mat) <- make.unique(display_labels)
  if (transform == "zscore") { mat <- t(scale(t(mat))); mat[!is.finite(mat)] <- 0 }
  annotation_col <- NULL
  if (!is.null(coldata) && all(c("sample_id", "condition") %in% names(coldata))) {
    ann <- coldata[match(colnames(mat), as.character(coldata$sample_id)), , drop = FALSE]
    annotation_col <- data.frame(" " = as.factor(ann$condition), row.names = colnames(mat), check.names = FALSE)
    if ("sample_label" %in% names(ann)) {
      labels <- as.character(ann$sample_label); missing_label <- is.na(labels) | !nzchar(trimws(labels))
      labels[missing_label] <- colnames(mat)[missing_label]; colnames(mat) <- make.unique(labels); rownames(annotation_col) <- colnames(mat)
    }
  }
  list(matrix = mat, annotation_col = annotation_col)
}

make_expression_heatmap <- function(prepared, cluster_rows = TRUE, cluster_cols = TRUE, transform = c("vst", "zscore"),
                                    color_up = "#B2182B", color_down = "#2166AC", font_family = "serif") {
  transform <- match.arg(transform)
  if (!requireNamespace("pheatmap", quietly = TRUE)) stop("Package 'pheatmap' is required for expression heatmaps.")
  color_limit <- max(abs(prepared$matrix), na.rm = TRUE)
  if (!is.finite(color_limit) || color_limit == 0) color_limit <- 1
  args <- list(mat = prepared$matrix, color = grDevices::colorRampPalette(c(color_down, "#F7F7F7", color_up))(100),
    breaks = seq(-color_limit, color_limit, length.out = 101),
    cluster_rows = isTRUE(cluster_rows) && nrow(prepared$matrix) > 1,
    cluster_cols = isTRUE(cluster_cols) && ncol(prepared$matrix) > 1, annotation_col = prepared$annotation_col,
    border_color = NA, fontsize_row = if (nrow(prepared$matrix) > 60) 5 else 8, fontsize_col = 9,
    annotation_colors = list(
      " " = setNames(
        rep(c("gray40", "gray80"),
            length.out = nlevels(droplevels(prepared$annotation_col[[1]]))),
        levels(droplevels(prepared$annotation_col[[1]]))
      )
    ),
    fontfamily = font_family,
    main = if (transform == "zscore") "Expression heatmap (gene Z-scores)" else "Expression heatmap (VST)", silent = TRUE)
  do.call(pheatmap::pheatmap, args)
}

prepare_gsea_ranks <- function(de_df, id_col = ".gsea_gene_id",
                               ranking = c("stat", "signed_p", "log2fc")) {
  ranking <- match.arg(ranking)
  if (is.null(de_df) || !nrow(de_df) || !id_col %in% names(de_df)) stop("No mapped genes are available for GSEA.")
  stat_col <- first_existing_col(de_df, c("stat", "Statistic", "waldStatistic", "WaldStatistic"))
  p_col <- first_existing_col(de_df, c("pValue", "pvalue", "PValue", "P.Value"))
  if (ranking == "stat" && is.null(stat_col)) stop("DESeq2 statistic is unavailable. Choose signed -log10(p) or log2FoldChange.")
  if (ranking == "signed_p" && is.null(p_col)) stop("Raw p-values are unavailable. Signed -log10(p) requires a pValue column.")
  if (!"log2FoldChange" %in% names(de_df)) stop("GSEA ranking requires log2FoldChange.")
  score <- switch(ranking,
    stat = suppressWarnings(as.numeric(de_df[[stat_col]])),
    log2fc = suppressWarnings(as.numeric(de_df$log2FoldChange)),
    signed_p = {
      p <- suppressWarnings(as.numeric(de_df[[p_col]]))
      positive <- p[is.finite(p) & p > 0]
      floor_p <- if (length(positive)) min(positive) * 0.1 else .Machine$double.xmin
      p[is.finite(p) & p <= 0] <- floor_p
      sign(suppressWarnings(as.numeric(de_df$log2FoldChange))) * -log10(pmax(p, .Machine$double.xmin))
    }
  )
  ids <- trimws(as.character(de_df[[id_col]]))
  keep <- !is.na(ids) & nzchar(ids) & is.finite(score)
  ranked <- data.frame(gene_id = ids[keep], score = score[keep], row_index = which(keep), stringsAsFactors = FALSE)
  if (nrow(ranked) < 10) stop("Too few genes have usable IDs and ranking values for GSEA.")
  ranked <- ranked[order(-abs(ranked$score), ranked$gene_id), , drop = FALSE]
  ranked <- ranked[!duplicated(ranked$gene_id), , drop = FALSE]
  ranked <- ranked[order(-ranked$score, ranked$gene_id), , drop = FALSE]
  tie_scale <- max(1, max(abs(ranked$score), na.rm = TRUE)) * 1e-12
  ranked$score <- ranked$score + rev(seq_len(nrow(ranked))) * tie_scale
  stats::setNames(ranked$score, ranked$gene_id)
}

gsea_go_adapter <- function(de_df, orgdb = "org.At.tair.db", keytype = "TAIR", ontology = "BP") {
  required <- c("AnnotationDbi", "GO.db", orgdb)
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "))
  orgdb_obj <- getExportedValue(orgdb, orgdb)
  keytype <- toupper(keytype)
  if (!keytype %in% AnnotationDbi::keytypes(orgdb_obj)) stop("Gene ID type '", keytype, "' is unavailable in ", orgdb, ".")
  de_df$.gsea_gene_id <- normalize_orgdb_gene_keys(de_df$gene_id, orgdb, keytype)
  keys <- unique(de_df$.gsea_gene_id[!is.na(de_df$.gsea_gene_id) & nzchar(de_df$.gsea_gene_id)])
  cols <- AnnotationDbi::columns(orgdb_obj)
  go_col <- if ("GOALL" %in% cols) "GOALL" else "GO"
  ont_col <- if ("ONTOLOGYALL" %in% cols) "ONTOLOGYALL" else "ONTOLOGY"
  annot <- suppressMessages(AnnotationDbi::select(orgdb_obj, keys = keys, keytype = keytype, columns = c(go_col, ont_col)))
  annot <- annot[!is.na(annot[[go_col]]) & annot[[ont_col]] == ontology, c(keytype, go_col), drop = FALSE]
  annot <- unique(annot)
  pathways <- split(as.character(annot[[keytype]]), as.character(annot[[go_col]]))
  pathways <- lapply(pathways, unique)
  labels <- stats::setNames(vapply(names(pathways), function(id) {
    tryCatch(GO.db::GOTERM[[id]]@Term, error = function(e) id)
  }, character(1)), names(pathways))
  list(de = de_df, pathways = pathways, labels = labels, database = paste("GO", ontology))
}

gsea_te_superfamily_adapter <- function(
    de_df,
    description_file = "https://github.com/Yo-yerush/RA_lab_db/raw/refs/heads/main/description_files/At_custom_description_file.csv.gz",
    te_file = "https://raw.githubusercontent.com/Yo-yerush/RA_lab_db/refs/heads/main/description_files/TAIR10_Transposable_Elements.txt") {
  if (!exists("load_te_gene_map", mode = "function") || !exists("load_te_file", mode = "function")) {
    stop("Arabidopsis TE annotation helpers are unavailable.")
  }
  de_df$.gsea_gene_id <- normalize_gene_id(de_df$gene_id)
  gene_map <- load_te_gene_map(description_file)
  te_meta <- load_te_file(te_file)
  te_map <- merge(gene_map, te_meta, by = "Derives_from")
  te_map$gene_id <- normalize_gene_id(te_map$gene_id)
  te_map$Transposon_Super_Family <- trimws(as.character(te_map$Transposon_Super_Family))
  te_map <- unique(te_map[
    !is.na(te_map$gene_id) & nzchar(te_map$gene_id) &
      !is.na(te_map$Transposon_Super_Family) & nzchar(te_map$Transposon_Super_Family),
    c("gene_id", "Transposon_Super_Family"), drop = FALSE
  ])
  if (!nrow(te_map)) stop("No Arabidopsis TE genes could be mapped to TE superfamilies.")
  pathways <- split(te_map$gene_id, te_map$Transposon_Super_Family)
  pathways <- lapply(pathways, unique)
  labels <- stats::setNames(paste0("TEG: ", names(pathways)), names(pathways))
  list(
    de = de_df,
    pathways = pathways,
    labels = labels,
    database = "Arabidopsis TEG superfamilies"
  )
}

gsea_database_adapter <- function(de_df, database, orgdb = NULL, keytype = NULL,
                                  kegg_species = "ath", msigdb_species = "Homo sapiens",
                                  pmn_cyc_db = "AraCyc", gmt_file = NULL) {
  database <- match.arg(database, c("go_bp", "kegg", "hallmark", "pmn", "te_superfamily", "gmt"))
  if (database == "go_bp") return(gsea_go_adapter(de_df, orgdb, keytype, "BP"))
  if (database == "kegg") {
    mapped <- map_de_ids_for_kegg(de_df, gene_id_type = keytype, orgdb = orgdb)
    mapped$.gsea_gene_id <- clean_gene_id(mapped$gene_id)
    dat <- get_kegg_genes_cached(kegg_species)
    pathways <- lapply(dat$genes_by_pathway, function(x) unique(clean_gene_id(x)))
    return(list(de = mapped, pathways = pathways, labels = dat$pathway_names, database = paste("KEGG", kegg_species)))
  }
  if (database == "hallmark") {
    hallmark_ids <- trimws(as.character(de_df$gene_id))
    hallmark_ids <- sub("\\.0$", "", hallmark_ids)
    if (toupper(keytype %||% "SYMBOL") %in% c("SYMBOL", "TAIR", "ENSEMBL")) hallmark_ids <- toupper(hallmark_ids)
    hallmark_ids[is.na(hallmark_ids) | !nzchar(hallmark_ids)] <- NA_character_
    de_df$.gsea_gene_id <- hallmark_ids
    pathways <- load_msigdb_hallmark_sets(msigdb_species, keytype)
    labels <- stats::setNames(gsub("_", " ", sub("^HALLMARK_", "", names(pathways))), names(pathways))
    return(list(de = de_df, pathways = pathways, labels = labels, database = "MSigDB Hallmark"))
  }
  if (database == "pmn") {
    de_df$.gsea_gene_id <- gene_join_key(de_df$gene_id)
    dat <- get_pmn_genes(pmn_cyc_db)
    return(list(de = de_df, pathways = dat$genes_by_pathway, labels = dat$pathway_names, database = paste("PMN", pmn_cyc_db)))
  }
  if (database == "te_superfamily") return(gsea_te_superfamily_adapter(de_df))
  if (is.null(gmt_file) || !file.exists(gmt_file)) stop("Upload a GMT file before running custom GSEA.")
  if (!requireNamespace("fgsea", quietly = TRUE)) stop("Package 'fgsea' is required for GMT input.")
  de_df$.gsea_gene_id <- gene_join_key(de_df$gene_id)
  pathways <- fgsea::gmtPathways(gmt_file)
  pathways <- lapply(pathways, gene_join_key)
  list(de = de_df, pathways = pathways, labels = stats::setNames(names(pathways), names(pathways)), database = "Custom GMT")
}

run_fgsea_analysis <- function(de_df, database, ranking = c("stat", "signed_p", "log2fc"),
                               min_size = 15, max_size = 500, orgdb = NULL, keytype = NULL,
                               kegg_species = "ath", msigdb_species = "Homo sapiens",
                               pmn_cyc_db = "AraCyc", gmt_file = NULL) {
  if (!requireNamespace("fgsea", quietly = TRUE)) stop("Package 'fgsea' is required for Gene Set Enrichment Analysis.")
  ranking <- match.arg(ranking)
  adapter <- gsea_database_adapter(de_df, database, orgdb, keytype, kegg_species, msigdb_species, pmn_cyc_db, gmt_file)
  ranks <- prepare_gsea_ranks(adapter$de, ranking = ranking)
  overlap <- lengths(lapply(adapter$pathways, intersect, y = names(ranks)))
  if (!length(overlap) || max(overlap) < min_size) stop("No gene sets have enough genes overlapping the ranked list. Check organism and Gene ID settings.")
  res <- fgsea::fgseaMultilevel(pathways = adapter$pathways, stats = ranks,
                                minSize = as.integer(min_size), maxSize = as.integer(max_size),
                                eps = 1e-10, nproc = 1)
  res <- as.data.frame(res, stringsAsFactors = FALSE)
  if (!nrow(res)) stop("No gene sets passed the selected size filters.")
  res$Term <- unname(adapter$labels[as.character(res$pathway)])
  missing_term <- is.na(res$Term) | !nzchar(res$Term)
  res$Term[missing_term] <- as.character(res$pathway[missing_term])
  res$Direction <- ifelse(res$NES >= 0, "Positive", "Negative")
  res$leading_edge_genes <- vapply(res$leadingEdge, function(x) paste(x, collapse = "; "), character(1))
  res <- res[order(res$padj, -abs(res$NES), na.last = TRUE), , drop = FALSE]
  rownames(res) <- NULL
  list(results = res, pathways = adapter$pathways, labels = adapter$labels, ranks = ranks,
       mapped_de = adapter$de, database = adapter$database, ranking = ranking)
}

gsea_results_for_display <- function(gsea_result) {
  out <- gsea_result$results
  out$leadingEdge <- NULL
  first <- intersect(c("pathway", "Term", "NES", "padj", "pval", "size", "leading_edge_genes"), names(out))
  out[, c(first, setdiff(names(out), first)), drop = FALSE]
}

make_gsea_nes_plot <- function(gsea_result, fdr_cutoff = 0.05, top_n = 20,
                               color_up = "#B2182B", color_down = "#2166AC",
                               plot_theme = "classic", font_family = "serif") {
  d <- gsea_result$results
  d <- d[is.finite(d$NES) & is.finite(d$padj) & d$padj <= fdr_cutoff, , drop = FALSE]
  if (!nrow(d)) stop("No GSEA pathways pass the current FDR cutoff.")
  d <- head(d[order(d$padj, -abs(d$NES)), , drop = FALSE], top_n)
  term_labels <- make.unique(stringr::str_trunc(d$Term, 65))
  d$Term_plot <- factor(term_labels, levels = rev(term_labels))
  ggplot2::ggplot(d, ggplot2::aes(x = NES, y = Term_plot, size = size, color = Direction)) +
    ggplot2::geom_point(alpha = 0.85) +
    ggplot2::scale_color_manual(values = c(Positive = color_up, Negative = color_down)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(title = paste0(gsea_result$database, " GSEA"), x = "Normalized enrichment score (NES)", y = NULL, size = "Set size", color = NULL)
}

make_gsea_enrichment_plot <- function(gsea_result, pathway, plot_theme = "classic", font_family = "serif") {
  if (is.null(pathway) || !pathway %in% names(gsea_result$pathways)) stop("Select a GSEA pathway.")
  term <- unname(gsea_result$labels[pathway]); if (is.na(term) || !nzchar(term)) term <- pathway
  fgsea::plotEnrichment(gsea_result$pathways[[pathway]], gsea_result$ranks) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(title = term, subtitle = pathway, x = "Rank in ordered gene list", y = "Running enrichment score")
}

gsea_pathway_gene_table <- function(gsea_result, pathway, leading_only = FALSE) {
  if (is.null(pathway) || !pathway %in% names(gsea_result$pathways)) return(data.frame())
  genes <- if (isTRUE(leading_only)) {
    hit <- gsea_result$results[gsea_result$results$pathway == pathway, , drop = FALSE]
    if (!nrow(hit)) character() else hit$leadingEdge[[1]]
  } else gsea_result$pathways[[pathway]]
  d <- gsea_result$mapped_de[gsea_result$mapped_de$.gsea_gene_id %in% genes, , drop = FALSE]
  if (!nrow(d)) return(data.frame())
  d$GSEA_pathway <- pathway
  d$GSEA_term <- unname(gsea_result$labels[pathway])
  d$Leading_edge <- d$.gsea_gene_id %in% (gsea_result$results$leadingEdge[[match(pathway, gsea_result$results$pathway)]] %||% character())
  d <- d[order(match(d$.gsea_gene_id, genes), d$padj, na.last = TRUE), , drop = FALSE]
  d$.gsea_gene_id <- NULL
  rownames(d) <- NULL
  d
}

make_gsea_pathway_volcano <- function(gsea_result, pathway, alpha = 0.05, lfc_cutoff = 1,
                                      color_up = "#B2182B", color_down = "#2166AC", color_ns = "#B3B3B3",
                                      point_size = 1, point_alpha = 0.65,
                                      plot_theme = "classic", font_family = "serif", p_col = "padj") {
  if (is.null(pathway) || !pathway %in% names(gsea_result$pathways)) stop("Select a GSEA pathway.")
  d <- gsea_result$mapped_de
  members <- d$.gsea_gene_id %in% gsea_result$pathways[[pathway]]
  d <- d[members, , drop = FALSE]
  if (!nrow(d)) stop("No loaded genes match the selected GSEA pathway.")
  d <- classify_de(d, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  d$neg_log10_p <- -log10(pmax(gene_p_values(d, p_col), .Machine$double.xmin))
  term <- unname(gsea_result$labels[pathway]); if (is.na(term) || !nzchar(term)) term <- pathway
  ggplot2::ggplot(d, ggplot2::aes(log2FoldChange, neg_log10_p, color = DE_class)) +
    ggplot2::geom_point(size = point_size, alpha = point_alpha) +
    ggplot2::scale_color_manual(
      values = c(up = color_up, down = color_down, not_significant = color_ns),
      labels = c(up = "Upregulated", down = "Downregulated", not_significant = "Not significant")
    ) +
    ggplot2::geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 2, color = "grey55") +
    ggplot2::geom_hline(yintercept = -log10(alpha), linetype = 2, color = "grey55") +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(title = term, subtitle = pathway, x = "log2 fold change",
                  y = paste("-log10", tolower(gene_p_value_label(p_col))), color = "Class")
}

run_deseq2_from_rsem <- function(folder, coldata, treatment, control, lfc_shrink = FALSE, min_count = 10,
                                 effect_col = NULL, effect_level = NULL, use_interaction = FALSE,
                                 all_vs_control = TRUE, quant_type = "rsem", tx2gene_file = NULL,
                                 rsem_tx_ids = FALSE) {
  quant_type <- match.arg(quant_type, c("rsem", "salmon", "kallisto"))
  required <- c("DESeq2", "tximport", "tibble")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "))

  quant_table <- scan_tximport_quant_files(folder, quant_type, rsem_tx_ids = rsem_tx_ids)
  if (nrow(quant_table) == 0) {
    expected_file <- switch(
      quant_type,
      rsem = if (isTRUE(rsem_tx_ids)) ".isoforms.results" else ".genes.results",
      salmon = "quant.sf",
      kallisto = "abundance.tsv"
    )
    stop("No ", expected_file, " files were found in the selected folder.")
  }

  coldata <- normalize_coldata(coldata, sample_col = "sample_id", condition_col = "condition", label_col = "sample_label")
  if (identical(quant_type, "rsem")) {
    coldata$sample_id <- sub("\\.(genes|isoforms)\\.results$", "", basename(coldata$sample_id))
  }
  rownames(coldata) <- coldata$sample_id
  quant_table <- quant_table[match(coldata$sample_id, quant_table$sample_id), , drop = FALSE]
  if (any(is.na(quant_table$file))) {
    missing_samples <- coldata$sample_id[is.na(quant_table$file)]
    stop("These colData sample_id values do not match ", quant_type, " quantification files: ", paste(missing_samples, collapse = ", "))
  }

  if (!treatment %in% coldata$condition) stop("Treatment is not present in colData condition column.")
  if (!control %in% coldata$condition) stop("Control is not present in colData condition column.")

  coldata$condition <- factor(coldata$condition)
  coldata$condition <- stats::relevel(coldata$condition, ref = control)
  design_formula <- ~ condition
  results_contrast <- c("condition", treatment, control)
  contrast_label <- paste0("condition: ", treatment, " vs ", control)
  design_label <- "~ condition"

  if (!is.null(effect_col) && nzchar(effect_col) && identical(effect_col, "condition")) {
    if (isTRUE(use_interaction)) {
      stop("Interaction requires a separate effect column in colData, not the condition column itself.")
    }
    design_label <- "~ condition"
    contrast_label <- paste0("condition: ", treatment, " vs ", control, " in a multi-level condition column")
  } else if (!is.null(effect_col) && nzchar(effect_col)) {
    if (!effect_col %in% names(coldata)) stop("Selected effect column is not present in colData.")
    effect_values <- trimws(as.character(coldata[[effect_col]]))
    effect_values[!nzchar(effect_values)] <- NA_character_
    coldata$de_effect <- factor(effect_values)
    coldata <- coldata[!is.na(coldata$de_effect), , drop = FALSE]
    if (nrow(coldata) == 0) stop("No samples remain after removing missing values from the selected effect column.")
    if (!treatment %in% coldata$condition) stop("Treatment is not present after removing missing values from the selected effect column.")
    if (!control %in% coldata$condition) stop("Control is not present after removing missing values from the selected effect column.")
    if (is.null(effect_level) || !nzchar(effect_level)) {
      effect_level <- levels(coldata$de_effect)[1]
    }
    if (!effect_level %in% levels(coldata$de_effect)) stop("Selected effect level is not present in the effect column.")
    coldata$de_effect <- stats::relevel(coldata$de_effect, ref = effect_level)

    if (isTRUE(use_interaction)) {
      has_treatment_at_effect <- any(coldata$condition == treatment & coldata$de_effect == effect_level)
      has_control_at_effect <- any(coldata$condition == control & coldata$de_effect == effect_level)
      if (!has_treatment_at_effect || !has_control_at_effect) {
        stop("For the interaction test, both treatment and control must have samples at effect level '", effect_level, "'.")
      }
      design_formula <- ~ condition + de_effect + condition:de_effect
      design_label <- paste0("~ condition + ", effect_col, " + condition:", effect_col)
      contrast_label <- paste0("condition: ", treatment, " vs ", control, " at ", effect_col, " = ", effect_level, " (", effect_col, " re-leveled as reference)")
    } else {
      design_formula <- ~ condition + de_effect
      design_label <- paste0("~ condition + ", effect_col)
      contrast_label <- paste0("condition: ", treatment, " vs ", control, " adjusted for ", effect_col, " (reference: ", effect_level, ")")
    }
  }

  coldata$condition <- droplevels(coldata$condition)
  if ("de_effect" %in% names(coldata)) coldata$de_effect <- droplevels(coldata$de_effect)

  quant_table <- quant_table[match(coldata$sample_id, quant_table$sample_id), , drop = FALSE]
  files <- quant_table$file
  names(files) <- coldata$sample_id

  transcript_data <- NULL
  if (identical(quant_type, "rsem")) {
    if (isTRUE(rsem_tx_ids)) {
      tx2gene <- read_tx2gene_table(tx2gene_file)
      txi <- tximport::tximport(files, type = "rsem", txIn = TRUE, txOut = FALSE, tx2gene = tx2gene)
    } else {
      txi <- tximport::tximport(files, type = "rsem", txIn = FALSE, txOut = FALSE)
    }
  } else {
    tx2gene <- read_tx2gene_table(tx2gene_file)
    txi <- tximport::tximport(files, type = quant_type, tx2gene = tx2gene)
  }
  if (quant_type %in% c("salmon", "kallisto") || (identical(quant_type, "rsem") && isTRUE(rsem_tx_ids))) {
    tx_args <- list(
      files = files,
      type = quant_type,
      txOut = TRUE,
      tx2gene = tx2gene,
      countsFromAbundance = "dtuScaledTPM"
    )
    if (identical(quant_type, "rsem")) tx_args$txIn <- TRUE
    txi_tx <- tryCatch(
      do.call(tximport::tximport, tx_args),
      error = function(e) {
        tx_args$countsFromAbundance <- "scaledTPM"
        do.call(tximport::tximport, tx_args)
      }
    )
    mapped_tx <- intersect(rownames(txi_tx$counts), tx2gene$TXNAME)
    if (length(mapped_tx) > 0) {
      tx_map <- tx2gene[match(mapped_tx, tx2gene$TXNAME), , drop = FALSE]
      transcript_data <- list(
        counts = txi_tx$counts[mapped_tx, , drop = FALSE],
        abundance = txi_tx$abundance[mapped_tx, , drop = FALSE],
        length = txi_tx$length[mapped_tx, , drop = FALSE],
        imported_transcripts = nrow(txi_tx$counts),
        mapped_transcripts = length(mapped_tx),
        tx2gene = tx_map,
        coldata = coldata,
        treatment = treatment,
        control = control,
        quant_type = quant_type,
        scaling = tx_args$countsFromAbundance,
        use_interaction = isTRUE(use_interaction) && "de_effect" %in% names(coldata)
      )
    }
  }
  txi$length[txi$length == 0] <- 1
  dds <- DESeq2::DESeqDataSetFromTximport(txi, colData = coldata, design = design_formula)
  keep <- rowSums(DESeq2::counts(dds)) >= min_count
  dds <- dds[keep, ]
  dds <- DESeq2::DESeq(dds)

  result_table_for_contrast <- function(contrast_vec) {
    res <- DESeq2::results(dds, contrast = contrast_vec, alpha = 0.05)
    if (isTRUE(lfc_shrink)) {
      if (requireNamespace("ashr", quietly = TRUE)) {
        res <- DESeq2::lfcShrink(dds, contrast = contrast_vec, res = res, type = "ashr")
      } else {
        warning("Package 'ashr' is not installed, so lfcShrink was skipped.")
      }
    }
    res_df <- as.data.frame(res)
    res_df$gene_id <- rownames(res_df)
    res_df <- tibble::as_tibble(res_df)
    if ("pvalue" %in% names(res_df)) names(res_df)[names(res_df) == "pvalue"] <- "pValue"
    res_df <- res_df[, c("gene_id", setdiff(names(res_df), "gene_id"))]
    res_df <- standardize_de_table(res_df, merge_default_description = FALSE)
    res_df[order(res_df$padj), , drop = FALSE]
  }

  res <- DESeq2::results(dds, contrast = results_contrast, alpha = 0.05)
  if (isTRUE(lfc_shrink)) {
    if (requireNamespace("ashr", quietly = TRUE)) {
      res <- DESeq2::lfcShrink(dds, contrast = results_contrast, res = res, type = "ashr")
    } else {
      warning("Package 'ashr' is not installed, so lfcShrink was skipped.")
    }
  }
  res_df <- as.data.frame(res)
  res_df$gene_id <- rownames(res_df)
  res_df <- tibble::as_tibble(res_df)
  if ("pvalue" %in% names(res_df)) names(res_df)[names(res_df) == "pvalue"] <- "pValue"
  res_df <- res_df[, c("gene_id", setdiff(names(res_df), "gene_id"))]
  res_df <- standardize_de_table(res_df, merge_default_description = FALSE)
  res_df <- res_df[order(res_df$padj), , drop = FALSE]

  all_comparisons <- NULL
  if (isTRUE(all_vs_control)) {
    comparison_levels <- setdiff(levels(coldata$condition), control)
    comparison_tables <- lapply(comparison_levels, function(level) {
      result_table_for_contrast(c("condition", level, control))
    })
    names(comparison_tables) <- paste0(comparison_levels, "_vs_", control)
    all_comparisons <- list(
      control = control,
      comparisons = comparison_levels,
      tables = comparison_tables
    )
  }

  norm_counts <- as.data.frame(DESeq2::counts(dds, normalized = TRUE))
  norm_counts$gene_id <- clean_gene_id(rownames(norm_counts))
  norm_counts <- norm_counts[, c("gene_id", setdiff(names(norm_counts), "gene_id"))]

  vst_obj <- if (nrow(dds) < 1000) {
    DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
  } else {
    DESeq2::vst(dds, blind = FALSE)
  }
  pca_data <- DESeq2::plotPCA(vst_obj, intgroup = "condition", returnData = TRUE)
  percentVar <- round(100 * attr(pca_data, "percentVar"), 1)
  pca_data$name <- rownames(pca_data)
  pca_data$sample_label <- coldata$sample_label[match(pca_data$name, coldata$sample_id)]
  pca_data$percentVar1 <- percentVar[1]
  pca_data$percentVar2 <- percentVar[2]
  qc_result <- calculate_deseq2_qc(
    dds = dds, result = res, raw_counts = txi$counts[, coldata$sample_id, drop = FALSE],
    coldata = coldata, initial_features = nrow(txi$counts), min_count = min_count,
    input_label = switch(quant_type, rsem = "RSEM", salmon = "Salmon", kallisto = "Kallisto")
  )

  list(
    de_table = res_df,
    norm_counts = norm_counts,
    vst_counts = {
      x <- as.data.frame(SummarizedExperiment::assay(vst_obj), check.names = FALSE)
      x$gene_id <- clean_gene_id(rownames(x))
      x[, c("gene_id", setdiff(names(x), "gene_id")), drop = FALSE]
    },
    pca_table = pca_data,
    all_comparisons = all_comparisons,
    summary = paste(c(
      paste0("Design formula: ", design_label),
      paste0("Contrast: ", contrast_label),
      if (isTRUE(all_vs_control)) paste0("All comparisons vs control: ", paste(setdiff(levels(coldata$condition), control), collapse = ", "), " vs ", control) else NULL,
      capture.output(summary(res))
    ), collapse = "\n"),
    design_formula = design_label,
    contrast = contrast_label,
    coldata = coldata,
    transcript_data = transcript_data,
    qc_result = qc_result
  )
}

transcript_usage_matrices <- function(transcript_data) {
  if (is.null(transcript_data) || is.null(transcript_data$abundance) || is.null(transcript_data$tx2gene)) {
    stop("Transcript-level abundance and tx2gene data are required.")
  }
  abundance <- as.matrix(transcript_data$abundance)
  map <- as.data.frame(transcript_data$tx2gene, stringsAsFactors = FALSE)
  map <- map[match(rownames(abundance), map$TXNAME), , drop = FALSE]
  keep <- !is.na(map$TXNAME) & !is.na(map$GENEID) & nzchar(map$TXNAME) & nzchar(map$GENEID)
  abundance <- abundance[keep, , drop = FALSE]
  map <- map[keep, , drop = FALSE]
  usage <- matrix(0, nrow = nrow(abundance), ncol = ncol(abundance),
                  dimnames = dimnames(abundance))
  gene_rows <- split(seq_len(nrow(map)), map$GENEID)
  for (idx in gene_rows) {
    totals <- colSums(abundance[idx, , drop = FALSE], na.rm = TRUE)
    positive <- is.finite(totals) & totals > 0
    if (any(positive)) {
      usage[idx, positive] <- sweep(abundance[idx, positive, drop = FALSE], 2, totals[positive], "/")
    }
  }
  list(abundance = abundance, usage = usage, map = map)
}

make_dtu_usage_long <- function(transcript_data) {
  x <- transcript_usage_matrices(transcript_data)
  cd <- as.data.frame(transcript_data$coldata, stringsAsFactors = FALSE)
  cd <- cd[match(colnames(x$usage), cd$sample_id), , drop = FALSE]
  rows <- lapply(seq_len(nrow(x$usage)), function(i) {
    data.frame(
      gene_id = x$map$GENEID[i],
      transcript_id = x$map$TXNAME[i],
      sample_id = colnames(x$usage),
      sample_label = cd$sample_label %||% cd$sample_id,
      condition = as.character(cd$condition),
      usage = as.numeric(x$usage[i, ]),
      abundance = as.numeric(x$abundance[i, ]),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

audit_dtu_feature_filters <- function(counts_mat, map, min_feature_count = 10,
                                      min_feature_prop = 0.05, min_samples = 2) {
  counts_mat <- as.matrix(counts_mat)
  storage.mode(counts_mat) <- "numeric"
  counts_mat[!is.finite(counts_mat) | counts_mat < 0] <- 0
  map <- as.data.frame(map, stringsAsFactors = FALSE)
  if (nrow(map) != nrow(counts_mat)) stop("Transcript mapping does not match the count matrix.")
  out <- data.frame(
    gene_id = as.character(map$GENEID),
    transcript_id = as.character(map$TXNAME),
    passed_dtu_filter = FALSE,
    stringsAsFactors = FALSE
  )
  min_samples <- max(1L, as.integer(min_samples))
  gene_rows <- split(seq_len(nrow(map)), as.character(map$GENEID))
  for (idx in gene_rows) {
    if (length(idx) < 2L) next
    gene_counts <- counts_mat[idx, , drop = FALSE]
    gene_expression_ok <- sum(colSums(gene_counts, na.rm = TRUE) >= min_feature_count) >= min_samples
    if (!gene_expression_ok) next

    positive <- rowSums(gene_counts > 0, na.rm = TRUE) > 0
    count_ok <- rowSums(gene_counts >= min_feature_count, na.rm = TRUE) >= min_samples
    candidates <- which(positive & count_ok)
    if (!length(candidates)) next
    candidate_counts <- gene_counts[candidates, , drop = FALSE]
    usable_samples <- colSums(candidate_counts, na.rm = TRUE) > 0 & !is.na(candidate_counts[1, ])
    if (sum(usable_samples) < min_samples) next
    proportions <- sweep(
      candidate_counts[, usable_samples, drop = FALSE],
      2,
      colSums(candidate_counts[, usable_samples, drop = FALSE], na.rm = TRUE),
      "/"
    )
    prop_ok <- rowSums(proportions >= min_feature_prop, na.rm = TRUE) >= min_samples
    out$passed_dtu_filter[idx[candidates[prop_ok]]] <- TRUE
  }
  out
}

run_dtu_analysis <- function(transcript_data, de_df = NULL, norm_counts = NULL,
                             min_feature_count = 10, min_feature_prop = 0.05,
                             min_samples = 2, fdr_cutoff = 0.05,
                             min_delta_usage = 0.1, dge_alpha = 0.05,
                             dge_lfc_cutoff = 1, seed = 123, dge_p_col = "padj") {
  required <- c("DRIMSeq", "stageR")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "),
                            ". Run install_packages.R and restart the app.")
  if (is.null(transcript_data$counts) || is.null(transcript_data$tx2gene) || is.null(transcript_data$coldata)) {
    stop("No retained transcript-level quantification is available.")
  }
  counts_mat <- as.matrix(transcript_data$counts)
  storage.mode(counts_mat) <- "numeric"
  counts_mat[!is.finite(counts_mat) | counts_mat < 0] <- 0
  map <- as.data.frame(transcript_data$tx2gene, stringsAsFactors = FALSE)
  map <- map[match(rownames(counts_mat), map$TXNAME), , drop = FALSE]
  keep <- !is.na(map$TXNAME) & !is.na(map$GENEID) & nzchar(map$TXNAME) & nzchar(map$GENEID)
  counts_mat <- counts_mat[keep, , drop = FALSE]
  map <- map[keep, , drop = FALSE]
  all_mapped_counts <- counts_mat
  all_mapped_map <- map
  multi_gene <- names(which(table(map$GENEID) >= 2))
  keep <- map$GENEID %in% multi_gene
  counts_mat <- counts_mat[keep, , drop = FALSE]
  map <- map[keep, , drop = FALSE]
  if (nrow(counts_mat) < 2 || !length(multi_gene)) stop("No genes with at least two mapped transcripts are available for DTU.")

  cd <- as.data.frame(transcript_data$coldata, stringsAsFactors = FALSE)
  cd <- cd[match(colnames(counts_mat), cd$sample_id), , drop = FALSE]
  if (any(is.na(cd$sample_id))) stop("Transcript-count columns do not match colData sample IDs.")
  cd$condition <- factor(cd$condition)
  control <- transcript_data$control
  treatment <- transcript_data$treatment
  if (!all(c(control, treatment) %in% levels(cd$condition))) stop("Treatment/control levels are missing from transcript colData.")
  cd$condition <- stats::relevel(cd$condition, ref = control)
  group_n <- table(cd$condition)
  if (any(group_n[c(control, treatment)] < 2)) stop("DTU requires at least two biological replicates in each condition.")
  min_samples <- max(1L, min(as.integer(min_samples), min(group_n[c(control, treatment)])))
  filter_status <- audit_dtu_feature_filters(
    counts_mat = all_mapped_counts,
    map = all_mapped_map,
    min_feature_count = min_feature_count,
    min_feature_prop = min_feature_prop,
    min_samples = min_samples
  )

  count_df <- data.frame(
    gene_id = map$GENEID,
    feature_id = map$TXNAME,
    counts_mat,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  sample_df <- data.frame(sample_id = cd$sample_id, condition = cd$condition, stringsAsFactors = FALSE)
  if ("de_effect" %in% names(cd)) sample_df$de_effect <- cd$de_effect
  d <- DRIMSeq::dmDSdata(counts = count_df, samples = sample_df)
  d <- DRIMSeq::dmFilter(
    d,
    min_samps_feature_expr = min_samples,
    min_feature_expr = as.numeric(min_feature_count),
    min_samps_feature_prop = min_samples,
    min_feature_prop = as.numeric(min_feature_prop),
    min_samps_gene_expr = min_samples,
    min_gene_expr = as.numeric(min_feature_count)
  )
  
  filtered_counts <- DRIMSeq::counts(d)
  transcripts_per_gene <- table(filtered_counts$gene_id)
  keep_genes <- names(transcripts_per_gene[transcripts_per_gene >= 2L])

  if (!length(keep_genes)) {
    stop("No genes with at least two transcripts remained after DTU filtering.")
  }

  d <- d[names(d) %in% keep_genes, ]

  if (!nrow(DRIMSeq::counts(d))) stop("No genes passed the DTU expression and usage filters.")
  design_formula <- if ("de_effect" %in% names(sample_df) && isTRUE(transcript_data$use_interaction)) {
    ~ condition + de_effect + condition:de_effect
  } else if ("de_effect" %in% names(sample_df)) {
    ~ condition + de_effect
  } else {
    ~ condition
  }
  design <- stats::model.matrix(design_formula, data = DRIMSeq::samples(d))
  coef_candidates <- grep("^condition", colnames(design), value = TRUE)
  coef_candidates <- coef_candidates[!grepl(":", coef_candidates, fixed = TRUE)]
  if (length(coef_candidates) != 1) stop("Could not identify the treatment-versus-control coefficient for DTU.")
  set.seed(seed)
  d <- DRIMSeq::dmPrecision(d, design = design, verbose = 0)
  d <- DRIMSeq::dmFit(d, design = design, verbose = 0)
  d <- DRIMSeq::dmTest(d, coef = coef_candidates[1], verbose = 0)
  gene_res <- as.data.frame(DRIMSeq::results(d), stringsAsFactors = FALSE)
  tx_res <- as.data.frame(DRIMSeq::results(d, level = "feature"), stringsAsFactors = FALSE)

  # better safety check # gene_res <- gene_res[is.finite(gene_res$pvalue), , drop = FALSE]
  # better safety check # tx_res <- tx_res[is.finite(tx_res$pvalue) & tx_res$gene_id %in% gene_res$gene_id, , drop = FALSE]
  # better safety check # if (!nrow(gene_res) || !nrow(tx_res)) stop("DRIMSeq returned no finite DTU tests after filtering.")
  gene_res <- gene_res[
    is.finite(gene_res$pvalue),
    ,
    drop = FALSE
  ]
  
  tx_res <- tx_res[
    is.finite(tx_res$pvalue) &
      tx_res$gene_id %in% gene_res$gene_id,
    ,
    drop = FALSE
  ]
  
  # Removing non-finite transcript tests can leave some genes with only
  # one transcript. stageR DTU correction requires at least two.
  stage_transcript_counts <- table(tx_res$gene_id)
  
  stage_genes <- names(
    stage_transcript_counts[stage_transcript_counts >= 2L]
  )
  
  gene_res <- gene_res[
    gene_res$gene_id %in% stage_genes,
    ,
    drop = FALSE
  ]
  
  tx_res <- tx_res[
    tx_res$gene_id %in% stage_genes,
    ,
    drop = FALSE
  ]
  
  if (!nrow(gene_res) || !nrow(tx_res) || !length(stage_genes)) {
    stop(
      "No genes with at least two valid transcript tests remained for stageR."
    )
  }

  p_screen <- stats::setNames(gene_res$pvalue, gene_res$gene_id)
  p_confirmation <- matrix(tx_res$pvalue, ncol = 1,
                           dimnames = list(tx_res$feature_id, "transcript"))
  tx2gene_stage <- data.frame(
    txID = tx_res$feature_id,
    geneID = tx_res$gene_id,
    stringsAsFactors = FALSE
  )
  stage_obj <- stageR::stageRTx(
    pScreen = p_screen,
    pConfirmation = p_confirmation,
    pScreenAdjusted = FALSE,
    tx2gene = tx2gene_stage
  )
  stage_obj <- stageR::stageWiseAdjustment(stage_obj, method = "dtu", alpha = fdr_cutoff)
  stage_p <- as.data.frame(stageR::getAdjustedPValues(
    stage_obj, onlySignificantGenes = FALSE, order = FALSE
  ), stringsAsFactors = FALSE)
  gene_id_col <- first_existing_col(stage_p, c("geneID", "gene_id"))
  tx_id_col <- first_existing_col(stage_p, c("txID", "feature_id", "transcript_id"))
  gene_fdr_col <- first_existing_col(stage_p, c("gene", "gene_FDR"))
  tx_fdr_col <- first_existing_col(stage_p, c("transcript", "transcript_FDR"))
  if (any(vapply(list(gene_id_col, tx_id_col, gene_fdr_col, tx_fdr_col), is.null, logical(1)))) {
    stop("Unexpected stageR adjusted-p-value output.")
  }
  stage_tbl <- data.frame(
    gene_id = as.character(stage_p[[gene_id_col]]),
    transcript_id = as.character(stage_p[[tx_id_col]]),
    gene_FDR = suppressWarnings(as.numeric(stage_p[[gene_fdr_col]])),
    transcript_OFDR = suppressWarnings(as.numeric(stage_p[[tx_fdr_col]])),
    stringsAsFactors = FALSE
  )

  usage_long <- make_dtu_usage_long(transcript_data)
  usage_long <- usage_long[usage_long$transcript_id %in% tx_res$feature_id, , drop = FALSE]
  mean_usage <- stats::aggregate(usage ~ gene_id + transcript_id + condition, usage_long, mean, na.rm = TRUE)
  control_usage <- mean_usage[mean_usage$condition == control, c("gene_id", "transcript_id", "usage")]
  treatment_usage <- mean_usage[mean_usage$condition == treatment, c("gene_id", "transcript_id", "usage")]
  names(control_usage)[3] <- "control_usage"
  names(treatment_usage)[3] <- "treatment_usage"
  usage_summary <- merge(control_usage, treatment_usage, by = c("gene_id", "transcript_id"), all = TRUE)
  usage_summary$control_usage[is.na(usage_summary$control_usage)] <- 0
  usage_summary$treatment_usage[is.na(usage_summary$treatment_usage)] <- 0
  usage_summary$delta_usage <- usage_summary$treatment_usage - usage_summary$control_usage

  tx_out <- merge(tx_res, usage_summary,
                  by.x = c("gene_id", "feature_id"), by.y = c("gene_id", "transcript_id"), all.x = TRUE)
  names(tx_out)[names(tx_out) == "feature_id"] <- "transcript_id"
  tx_out <- merge(tx_out, stage_tbl, by = c("gene_id", "transcript_id"), all.x = TRUE)
  tx_out$DTU_transcript <- !is.na(tx_out$transcript_OFDR) & tx_out$transcript_OFDR <= fdr_cutoff
  tx_out <- tx_out[order(tx_out$gene_FDR, tx_out$transcript_OFDR, -abs(tx_out$delta_usage), na.last = TRUE), , drop = FALSE]

  gene_rows <- split(tx_out, tx_out$gene_id)
  gene_summary <- do.call(rbind, lapply(gene_rows, function(z) {
    control_top <- z$transcript_id[which.max(z$control_usage)]
    treatment_top <- z$transcript_id[which.max(z$treatment_usage)]
    gene_fdr <- z$gene_FDR[which(!is.na(z$gene_FDR))[1]]
    if (!length(gene_fdr)) gene_fdr <- NA_real_
    max_delta <- max(abs(z$delta_usage), na.rm = TRUE)
    dominance_switch <- !identical(control_top, treatment_top)
    data.frame(
      gene_id = z$gene_id[1],
      gene_FDR = gene_fdr,
      max_abs_delta_usage = max_delta,
      control_dominant_transcript = control_top,
      treatment_dominant_transcript = treatment_top,
      significant_transcripts = sum(z$DTU_transcript, na.rm = TRUE),
      DTU = is.finite(gene_fdr) && gene_fdr <= fdr_cutoff,
      isoform_switch = is.finite(gene_fdr) && gene_fdr <= fdr_cutoff &&
        is.finite(max_delta) && max_delta >= min_delta_usage && dominance_switch,
      stringsAsFactors = FALSE
    )
  }))
  rownames(gene_summary) <- NULL

  if (!is.null(de_df) && nrow(de_df)) {
    dge <- as.data.frame(de_df, stringsAsFactors = FALSE)
    dge$gene_key <- gene_join_key(dge$gene_id)
    gene_summary$gene_key <- gene_join_key(gene_summary$gene_id)
    dge <- dge[!duplicated(dge$gene_key), c("gene_key", intersect(c("log2FoldChange", "padj", "pValue", "Symbol", "Short_description"), names(dge))), drop = FALSE]
    gene_summary <- merge(gene_summary, dge, by = "gene_key", all.x = TRUE, sort = FALSE)
    gene_summary$gene_key <- NULL
  }
  dge_p <- gene_p_values(gene_summary, dge_p_col)
  dge_lfc <- gene_summary[["log2FoldChange"]] %||% rep(NA_real_, nrow(gene_summary))
  gene_summary$DGE <- !is.na(dge_p) & dge_p <= dge_alpha &
    !is.na(dge_lfc) & abs(dge_lfc) >= dge_lfc_cutoff
  gene_summary$Analysis_class <- ifelse(gene_summary$DGE & gene_summary$DTU, "DGE + DTU",
    ifelse(gene_summary$DGE, "DGE only", ifelse(gene_summary$DTU, "DTU only", "Neither")))
  gene_summary <- gene_summary[order(gene_summary$gene_FDR, -gene_summary$max_abs_delta_usage, na.last = TRUE), , drop = FALSE]

  gene_expression_long <- NULL
  if (!is.null(norm_counts) && nrow(norm_counts)) {
    nc <- as.data.frame(norm_counts, stringsAsFactors = FALSE)
    hit <- match(gene_join_key(gene_summary$gene_id), gene_join_key(nc$gene_id))
    nc <- nc[hit[!is.na(hit)], , drop = FALSE]
    if (nrow(nc)) {
      sample_cols <- intersect(cd$sample_id, names(nc))
      gene_expression_long <- do.call(rbind, lapply(seq_len(nrow(nc)), function(i) {
        data.frame(
          gene_id = nc$gene_id[i],
          sample_id = sample_cols,
          sample_label = cd$sample_label[match(sample_cols, cd$sample_id)] %||% sample_cols,
          condition = as.character(cd$condition[match(sample_cols, cd$sample_id)]),
          normalized_expression = as.numeric(nc[i, sample_cols, drop = TRUE]),
          stringsAsFactors = FALSE
        )
      }))
    }
  }

  annotation_columns <- intersect(
    c("Symbol", "Short_description"),
    names(gene_summary)
  )

  gene_summary <- dplyr::relocate(
    gene_summary,
    dplyr::any_of(annotation_columns),
    .after = gene_id
  )

  if (length(annotation_columns) > 0) {
    gene_annotations <- dplyr::select(
      gene_summary,
      gene_id,
      dplyr::all_of(annotation_columns)
    )

    tx_out <- dplyr::left_join(
      tx_out,
      gene_annotations,
      by = "gene_id"
    )

    tx_out <- dplyr::relocate(
      tx_out,
      dplyr::all_of(annotation_columns),
      .after = transcript_id
    )
  }

  list(
    gene_results = gene_summary,
    transcript_results = tx_out,
    filter_status = filter_status,
    usage_long = usage_long,
    gene_expression_long = gene_expression_long,
    treatment = treatment,
    control = control,
    fdr_cutoff = fdr_cutoff,
    min_delta_usage = min_delta_usage,
    filter_summary = paste(nrow(gene_summary), "genes and", nrow(tx_out), "transcripts tested"),
    replicate_warning = if (min(group_n[c(control, treatment)]) < 3) "Fewer than three replicates are available in at least one condition." else NULL
  )
}

make_transcript_viewer_data <- function(transcript_data, dtu_result = NULL,
                                        de_df = NULL, norm_counts = NULL) {
  if (is.null(transcript_data) || is.null(transcript_data$tx2gene)) {
    stop("Transcript-level quantification and tx2gene data are required.")
  }

  usage_long <- make_dtu_usage_long(transcript_data)
  if (!nrow(usage_long)) stop("No mapped transcript-level values are available.")
  control <- as.character(transcript_data$control %||% "")
  treatment <- as.character(transcript_data$treatment %||% "")

  mean_usage <- stats::aggregate(
    usage ~ gene_id + transcript_id + condition,
    usage_long,
    mean,
    na.rm = TRUE
  )
  control_usage <- mean_usage[
    mean_usage$condition == control,
    c("gene_id", "transcript_id", "usage"),
    drop = FALSE
  ]
  treatment_usage <- mean_usage[
    mean_usage$condition == treatment,
    c("gene_id", "transcript_id", "usage"),
    drop = FALSE
  ]
  names(control_usage)[3] <- "control_usage"
  names(treatment_usage)[3] <- "treatment_usage"
  all_transcripts <- unique(usage_long[, c("gene_id", "transcript_id"), drop = FALSE])
  transcript_results <- merge(
    all_transcripts,
    control_usage,
    by = c("gene_id", "transcript_id"),
    all.x = TRUE,
    sort = FALSE
  )
  transcript_results <- merge(
    transcript_results,
    treatment_usage,
    by = c("gene_id", "transcript_id"),
    all.x = TRUE,
    sort = FALSE
  )
  transcript_results$control_usage[is.na(transcript_results$control_usage)] <- 0
  transcript_results$treatment_usage[is.na(transcript_results$treatment_usage)] <- 0
  transcript_results$delta_usage <- transcript_results$treatment_usage - transcript_results$control_usage

  filter_status <- if (!is.null(dtu_result)) dtu_result$filter_status else NULL
  if (!is.null(filter_status) && nrow(filter_status)) {
    filter_status <- unique(as.data.frame(filter_status, stringsAsFactors = FALSE))
    transcript_results <- merge(
      transcript_results,
      filter_status[, intersect(c("gene_id", "transcript_id", "passed_dtu_filter"), names(filter_status)), drop = FALSE],
      by = c("gene_id", "transcript_id"),
      all.x = TRUE,
      sort = FALSE
    )
  } else {
    transcript_results$passed_dtu_filter <- NA
  }

  tested <- if (!is.null(dtu_result)) dtu_result$transcript_results else NULL
  if (!is.null(tested) && nrow(tested)) {
    tested <- as.data.frame(tested, stringsAsFactors = FALSE)
    statistic_columns <- intersect(
      c("gene_id", "transcript_id", "pvalue", "gene_FDR", "transcript_OFDR", "DTU_transcript"),
      names(tested)
    )
    tested <- tested[!duplicated(tested[, c("gene_id", "transcript_id"), drop = FALSE]), statistic_columns, drop = FALSE]
    transcript_results <- merge(
      transcript_results,
      tested,
      by = c("gene_id", "transcript_id"),
      all.x = TRUE,
      sort = FALSE
    )
  }
  for (column in c("pvalue", "gene_FDR", "transcript_OFDR")) {
    if (!column %in% names(transcript_results)) transcript_results[[column]] <- NA_real_
  }
  if (!"DTU_transcript" %in% names(transcript_results)) transcript_results$DTU_transcript <- NA
  transcript_results$DTU_tested <- is.finite(transcript_results$pvalue) &
    is.finite(transcript_results$gene_FDR)

  annotation_columns <- character()
  if (!is.null(de_df) && nrow(de_df)) {
    annotations <- as.data.frame(de_df, stringsAsFactors = FALSE)
    annotations$.viewer_gene_key <- gene_join_key(annotations$gene_id)
    annotation_columns <- intersect(c("Symbol", "Short_description"), names(annotations))
    annotations <- annotations[
      !duplicated(annotations$.viewer_gene_key),
      c(".viewer_gene_key", annotation_columns),
      drop = FALSE
    ]
    transcript_results$.viewer_gene_key <- gene_join_key(transcript_results$gene_id)
    transcript_results <- merge(
      transcript_results,
      annotations,
      by = ".viewer_gene_key",
      all.x = TRUE,
      sort = FALSE
    )
    transcript_results$.viewer_gene_key <- NULL
  }

  mapped_counts <- table(transcript_results$gene_id)
  gene_summary <- data.frame(
    gene_id = names(mapped_counts),
    mapped_transcripts = as.integer(mapped_counts),
    stringsAsFactors = FALSE
  )
  passed_counts <- stats::setNames(integer(nrow(gene_summary)), gene_summary$gene_id)
  if (any(!is.na(transcript_results$passed_dtu_filter))) {
    passed <- stats::aggregate(
      passed_dtu_filter ~ gene_id,
      transcript_results,
      function(x) sum(x %in% TRUE, na.rm = TRUE)
    )
    passed_counts[passed$gene_id] <- passed$passed_dtu_filter
  } else {
    passed_counts[] <- NA_integer_
  }
  tested_counts <- stats::setNames(integer(nrow(gene_summary)), gene_summary$gene_id)
  tested_rows <- transcript_results[transcript_results$DTU_tested %in% TRUE, , drop = FALSE]
  if (nrow(tested_rows)) {
    tested_table <- table(tested_rows$gene_id)
    tested_counts[names(tested_table)] <- as.integer(tested_table)
  }
  gene_summary$filter_passed_transcripts <- as.integer(passed_counts[gene_summary$gene_id])
  gene_summary$dtu_tested_transcripts <- as.integer(tested_counts[gene_summary$gene_id])

  if (!is.null(dtu_result) && !is.null(dtu_result$gene_results) && nrow(dtu_result$gene_results)) {
    gene_stats <- as.data.frame(dtu_result$gene_results, stringsAsFactors = FALSE)
    keep_stats <- intersect(
      c("gene_id", "gene_FDR", "DTU", "isoform_switch", "Analysis_class", "max_abs_delta_usage"),
      names(gene_stats)
    )
    gene_stats <- gene_stats[!duplicated(gene_stats$gene_id), keep_stats, drop = FALSE]
    gene_summary <- merge(gene_summary, gene_stats, by = "gene_id", all.x = TRUE, sort = FALSE)
  }
  for (column in c("gene_FDR", "max_abs_delta_usage")) {
    if (!column %in% names(gene_summary)) gene_summary[[column]] <- NA_real_
  }
  for (column in c("DTU", "isoform_switch")) {
    if (!column %in% names(gene_summary)) gene_summary[[column]] <- NA
  }
  if (!"Analysis_class" %in% names(gene_summary)) gene_summary$Analysis_class <- NA_character_
  if (length(annotation_columns)) {
    gene_annotations <- transcript_results[
      !duplicated(transcript_results$gene_id),
      c("gene_id", annotation_columns),
      drop = FALSE
    ]
    gene_summary <- merge(gene_summary, gene_annotations, by = "gene_id", all.x = TRUE, sort = FALSE)
  }

  gene_expression_long <- NULL
  if (!is.null(norm_counts) && nrow(norm_counts)) {
    nc <- as.data.frame(norm_counts, stringsAsFactors = FALSE)
    cd <- as.data.frame(transcript_data$coldata, stringsAsFactors = FALSE)
    viewer_genes <- unique(gene_summary$gene_id)
    hit <- match(gene_join_key(viewer_genes), gene_join_key(nc$gene_id))
    nc <- nc[hit[!is.na(hit)], , drop = FALSE]
    if (nrow(nc)) {
      sample_cols <- intersect(cd$sample_id, names(nc))
      gene_expression_long <- do.call(rbind, lapply(seq_len(nrow(nc)), function(i) {
        data.frame(
          gene_id = nc$gene_id[i],
          sample_id = sample_cols,
          sample_label = cd$sample_label[match(sample_cols, cd$sample_id)] %||% sample_cols,
          condition = as.character(cd$condition[match(sample_cols, cd$sample_id)]),
          normalized_expression = as.numeric(nc[i, sample_cols, drop = TRUE]),
          stringsAsFactors = FALSE
        )
      }))
    }
  }

  transcript_results <- transcript_results[
    match(
      paste(all_transcripts$gene_id, all_transcripts$transcript_id, sep = "\r"),
      paste(transcript_results$gene_id, transcript_results$transcript_id, sep = "\r")
    ),
    ,
    drop = FALSE
  ]
  rownames(transcript_results) <- NULL
  rownames(gene_summary) <- NULL
  list(
    transcript_results = transcript_results,
    gene_summary = gene_summary,
    usage_long = usage_long,
    gene_expression_long = gene_expression_long,
    control = control,
    treatment = treatment,
    dtu_available = !is.null(dtu_result)
  )
}

transcript_viewer_gene_status <- function(viewer_data, gene_id) {
  d <- viewer_data$gene_summary
  d <- d[d$gene_id == gene_id, , drop = FALSE]
  if (!nrow(d)) return("No mapped transcripts are available for this gene.")
  mapped <- as.integer(d$mapped_transcripts[1])
  if (mapped < 2L) return(paste0("Mapped transcripts: ", mapped, " — DTU not applicable"))
  if (!isTRUE(viewer_data$dtu_available)) {
    return(paste0("Mapped transcripts: ", mapped, " — DTU analysis not run"))
  }
  filter_passed <- as.integer(d$filter_passed_transcripts[1])
  formally_tested <- as.integer(d$dtu_tested_transcripts[1])
  if (!is.na(formally_tested) && formally_tested >= 2L && is.finite(d$gene_FDR[1])) {
    return(paste0(
      "Mapped transcripts: ", mapped,
      "; DTU-tested transcripts: ", formally_tested,
      " — DTU FDR = ", format.pval(d$gene_FDR[1], digits = 3, eps = 1e-04)
    ))
  }
  if (!is.na(filter_passed) && filter_passed < 2L) {
    return(paste0(
      "Mapped transcripts: ", mapped,
      "; DTU-tested transcripts: ", filter_passed,
      " — DTU not tested after filtering"
    ))
  }
  if (is.na(formally_tested) || formally_tested < 2L || !is.finite(d$gene_FDR[1])) {
    return(paste0(
      "Mapped transcripts: ", mapped,
      "; DTU-tested transcripts: ", ifelse(is.na(formally_tested), 0L, formally_tested),
      " — DTU not tested because fewer than two valid transcript tests remained"
    ))
  }
  paste0("Mapped transcripts: ", mapped, " — DTU result unavailable")
}

dtu_gene_usage_table <- function(viewer_data, gene_id) {
  d <- viewer_data$transcript_results
  d <- d[d$gene_id == gene_id, , drop = FALSE]
  if (!nrow(d)) return(data.frame())
  keep <- intersect(c("gene_id", "transcript_id", "Symbol", "Short_description",
                      "control_usage", "treatment_usage", "delta_usage",
                      "passed_dtu_filter", "DTU_tested", "pvalue", "gene_FDR",
                      "transcript_OFDR", "DTU_transcript"), names(d))
  d[, keep, drop = FALSE]
}

make_dtu_usage_plot <- function(viewer_data, gene_id, plot_theme = "classic", font_family = "serif",
                                color_palette = "default") {
  d <- viewer_data$usage_long[viewer_data$usage_long$gene_id == gene_id, , drop = FALSE]
  if (!nrow(d)) stop("No transcript-usage data are available for the selected gene.")
  result_levels <- viewer_data$transcript_results$transcript_id[
    viewer_data$transcript_results$gene_id == gene_id
  ]
  transcript_levels <- unique(c(as.character(result_levels), as.character(d$transcript_id)))
  transcript_levels <- transcript_levels[!is.na(transcript_levels) & nzchar(transcript_levels)]
  d$transcript_id <- factor(as.character(d$transcript_id), levels = transcript_levels)
  d$sample_display <- factor(d$sample_label, levels = unique(d$sample_label))
  p <- ggplot2::ggplot(d, ggplot2::aes(sample_display, usage, fill = transcript_id)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::facet_grid(. ~ condition, scales = "free_x", space = "free_x") +
    ggplot2::scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), limits = c(0, 1)) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(title = paste("Transcript usage:", gene_id), x = "Sample", y = "Within-gene usage", fill = "Transcript")
  palette_values <- pca_palette_values(length(transcript_levels), color_palette)
  if (!is.null(palette_values)) {
    names(palette_values) <- transcript_levels
    p <- p + ggplot2::scale_fill_manual(values = palette_values, drop = FALSE)
  }
  p
}

make_dtu_switch_plot <- function(viewer_data, gene_id, plot_theme = "classic", font_family = "serif",
                                 color_palette = "default") {
  d <- dtu_gene_usage_table(viewer_data, gene_id)
  if (!nrow(d)) stop("No transcript-usage data are available for the selected gene.")
  transcript_levels <- unique(as.character(d$transcript_id))
  long <- rbind(
    data.frame(transcript_id = d$transcript_id, condition = viewer_data$control, usage = d$control_usage),
    data.frame(transcript_id = d$transcript_id, condition = viewer_data$treatment, usage = d$treatment_usage)
  )
  long$transcript_id <- factor(as.character(long$transcript_id), levels = transcript_levels)
  long$condition <- factor(long$condition, levels = c(viewer_data$control, viewer_data$treatment))
  p <- ggplot2::ggplot(long, ggplot2::aes(condition, usage, group = transcript_id, color = transcript_id)) +
    ggplot2::geom_line(linewidth = 0.8, alpha = 0.8) +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), limits = c(0, 1)) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(title = paste("Mean isoform usage:", gene_id), x = NULL, y = "Mean within-gene usage", color = "Transcript")
  palette_values <- pca_palette_values(length(transcript_levels), color_palette)
  if (!is.null(palette_values)) {
    names(palette_values) <- transcript_levels
    p <- p + ggplot2::scale_color_manual(values = palette_values, drop = FALSE)
  }
  p
}

make_dtu_gene_expression_plot <- function(viewer_data, gene_id, plot_theme = "classic", font_family = "serif",
                                          color_trnt = "#ac783e", color_ctrl = "#505050",
                                          point_size = 2.4, point_alpha = 0.88,
                                          jitter_width = 0.12, box_width = 0.55,
                                          box_alpha = 0.28) {
  d <- viewer_data$gene_expression_long
  d <- d[d$gene_id == gene_id, , drop = FALSE]
  if (!nrow(d)) stop("Normalized gene-expression values are unavailable for the selected gene.")
  condition_levels <- c(viewer_data$control, viewer_data$treatment)
  condition_levels <- unique(condition_levels[!is.na(condition_levels) & nzchar(condition_levels)])
  d$condition <- factor(as.character(d$condition), levels = condition_levels)
  cols <- c(color_ctrl, color_trnt)
  cols <- stats::setNames(cols[seq_along(condition_levels)], condition_levels)
  ggplot2::ggplot(d, ggplot2::aes(condition, normalized_expression)) +
    ggplot2::geom_boxplot(width = box_width, alpha = box_alpha, outlier.shape = NA) +
    ggplot2::geom_jitter(
      ggplot2::aes(color = condition),
      width = jitter_width,
      height = 0,
      size = point_size,
      alpha = point_alpha
    ) +
    ggplot2::scale_color_manual(values = cols, guide = "none") +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(title = paste("Total gene expression:", gene_id), x = NULL, y = "DESeq2 normalized count")
}

make_dge_dtu_plot <- function(dtu_result, plot_theme = "classic", font_family = "serif",
                              color_palette = "default") {
  d <- dtu_result$gene_results
  d$dge_score <- -log10(pmax(as.numeric(d$padj), .Machine$double.xmin))
  d$dtu_score <- -log10(pmax(as.numeric(d$gene_FDR), .Machine$double.xmin))
  d <- d[is.finite(d$dge_score) & is.finite(d$dtu_score), , drop = FALSE]
  if (!nrow(d)) stop("No genes have both DGE and DTU adjusted p-values.")
  class_levels <- c("DGE + DTU", "DGE only", "DTU only", "Neither")
  d$Analysis_class <- factor(as.character(d$Analysis_class), levels = class_levels)
  cols <- c(
  "DGE + DTU" = "#7F3C8D",  # purple
  "DGE only" = "#E69F00",  # orange
  "DTU only" = "#009E73",  # green
  "Neither" = "#B3B3B370"   # gray
)
  if (!identical(color_palette %||% "default", "default")) {
    palette_values <- pca_palette_values(length(class_levels), color_palette)
    if (!is.null(palette_values)) cols <- stats::setNames(palette_values, class_levels)
  }
  ggplot2::ggplot(d, ggplot2::aes(dge_score, dtu_score, color = Analysis_class)) +
    ggplot2::geom_point(alpha = 0.7, size = 1.5) +
    ggplot2::scale_color_manual(values = cols, drop = FALSE) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(title = "Differential gene expression versus transcript usage",
                  x = "-log10 DGE adjusted p-value", y = "-log10 DTU gene FDR", color = NULL)
}

run_deseq2_from_featurecounts <- function(counts_file, coldata, treatment, control, lfc_shrink = FALSE, min_count = 10,
                                          effect_col = NULL, effect_level = NULL, use_interaction = FALSE,
                                          all_vs_control = TRUE) {
  required <- c("DESeq2", "tibble")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "))

  count_mat <- read_featurecounts_count_matrix(counts_file)
  coldata <- normalize_coldata(coldata, sample_col = "sample_id", condition_col = "condition", label_col = "sample_label")
  coldata$sample_id <- clean_featurecounts_sample_names(coldata$sample_id)
  rownames(coldata) <- coldata$sample_id
  missing_samples <- setdiff(coldata$sample_id, colnames(count_mat))
  if (length(missing_samples) > 0) {
    stop("These colData sample_id values do not match featureCounts columns: ", paste(missing_samples, collapse = ", "))
  }
  count_mat <- count_mat[, coldata$sample_id, drop = FALSE]

  if (!treatment %in% coldata$condition) stop("Treatment is not present in colData condition column.")
  if (!control %in% coldata$condition) stop("Control is not present in colData condition column.")

  coldata$condition <- factor(coldata$condition)
  coldata$condition <- stats::relevel(coldata$condition, ref = control)
  design_formula <- ~ condition
  results_contrast <- c("condition", treatment, control)
  contrast_label <- paste0("condition: ", treatment, " vs ", control)
  design_label <- "~ condition"

  if (!is.null(effect_col) && nzchar(effect_col) && identical(effect_col, "condition")) {
    if (isTRUE(use_interaction)) {
      stop("Interaction requires a separate effect column in colData, not the condition column itself.")
    }
    design_label <- "~ condition"
    contrast_label <- paste0("condition: ", treatment, " vs ", control, " in a multi-level condition column")
  } else if (!is.null(effect_col) && nzchar(effect_col)) {
    if (!effect_col %in% names(coldata)) stop("Selected effect column is not present in colData.")
    effect_values <- trimws(as.character(coldata[[effect_col]]))
    effect_values[!nzchar(effect_values)] <- NA_character_
    coldata$de_effect <- factor(effect_values)
    coldata <- coldata[!is.na(coldata$de_effect), , drop = FALSE]
    if (nrow(coldata) == 0) stop("No samples remain after removing missing values from the selected effect column.")
    if (!treatment %in% coldata$condition) stop("Treatment is not present after removing missing values from the selected effect column.")
    if (!control %in% coldata$condition) stop("Control is not present after removing missing values from the selected effect column.")
    count_mat <- count_mat[, coldata$sample_id, drop = FALSE]
    if (is.null(effect_level) || !nzchar(effect_level)) {
      effect_level <- levels(coldata$de_effect)[1]
    }
    if (!effect_level %in% levels(coldata$de_effect)) stop("Selected effect level is not present in the effect column.")
    coldata$de_effect <- stats::relevel(coldata$de_effect, ref = effect_level)

    if (isTRUE(use_interaction)) {
      has_treatment_at_effect <- any(coldata$condition == treatment & coldata$de_effect == effect_level)
      has_control_at_effect <- any(coldata$condition == control & coldata$de_effect == effect_level)
      if (!has_treatment_at_effect || !has_control_at_effect) {
        stop("For the interaction test, both treatment and control must have samples at effect level '", effect_level, "'.")
      }
      design_formula <- ~ condition + de_effect + condition:de_effect
      design_label <- paste0("~ condition + ", effect_col, " + condition:", effect_col)
      contrast_label <- paste0("condition: ", treatment, " vs ", control, " at ", effect_col, " = ", effect_level, " (", effect_col, " re-leveled as reference)")
    } else {
      design_formula <- ~ condition + de_effect
      design_label <- paste0("~ condition + ", effect_col)
      contrast_label <- paste0("condition: ", treatment, " vs ", control, " adjusted for ", effect_col, " (reference: ", effect_level, ")")
    }
  }

  coldata$condition <- droplevels(coldata$condition)
  if ("de_effect" %in% names(coldata)) coldata$de_effect <- droplevels(coldata$de_effect)

  dds <- DESeq2::DESeqDataSetFromMatrix(countData = count_mat, colData = coldata, design = design_formula)
  keep <- rowSums(DESeq2::counts(dds)) >= min_count
  dds <- dds[keep, ]
  dds <- DESeq2::DESeq(dds)

  result_table_for_contrast <- function(contrast_vec) {
    res <- DESeq2::results(dds, contrast = contrast_vec, alpha = 0.05)
    if (isTRUE(lfc_shrink)) {
      if (requireNamespace("ashr", quietly = TRUE)) {
        res <- DESeq2::lfcShrink(dds, contrast = contrast_vec, res = res, type = "ashr")
      } else {
        warning("Package 'ashr' is not installed, so lfcShrink was skipped.")
      }
    }
    res_df <- as.data.frame(res)
    res_df$gene_id <- rownames(res_df)
    res_df <- tibble::as_tibble(res_df)
    if ("pvalue" %in% names(res_df)) names(res_df)[names(res_df) == "pvalue"] <- "pValue"
    res_df <- res_df[, c("gene_id", setdiff(names(res_df), "gene_id"))]
    res_df <- standardize_de_table(res_df, merge_default_description = FALSE)
    res_df[order(res_df$padj), , drop = FALSE]
  }

  res <- DESeq2::results(dds, contrast = results_contrast, alpha = 0.05)
  if (isTRUE(lfc_shrink)) {
    if (requireNamespace("ashr", quietly = TRUE)) {
      res <- DESeq2::lfcShrink(dds, contrast = results_contrast, res = res, type = "ashr")
    } else {
      warning("Package 'ashr' is not installed, so lfcShrink was skipped.")
    }
  }
  res_df <- as.data.frame(res)
  res_df$gene_id <- rownames(res_df)
  res_df <- tibble::as_tibble(res_df)
  if ("pvalue" %in% names(res_df)) names(res_df)[names(res_df) == "pvalue"] <- "pValue"
  res_df <- res_df[, c("gene_id", setdiff(names(res_df), "gene_id"))]
  res_df <- standardize_de_table(res_df, merge_default_description = FALSE)
  res_df <- res_df[order(res_df$padj), , drop = FALSE]

  all_comparisons <- NULL
  if (isTRUE(all_vs_control)) {
    comparison_levels <- setdiff(levels(coldata$condition), control)
    comparison_tables <- lapply(comparison_levels, function(level) {
      result_table_for_contrast(c("condition", level, control))
    })
    names(comparison_tables) <- paste0(comparison_levels, "_vs_", control)
    all_comparisons <- list(
      control = control,
      comparisons = comparison_levels,
      tables = comparison_tables
    )
  }

  norm_counts <- as.data.frame(DESeq2::counts(dds, normalized = TRUE))
  norm_counts$gene_id <- clean_gene_id(rownames(norm_counts))
  norm_counts <- norm_counts[, c("gene_id", setdiff(names(norm_counts), "gene_id"))]

  vst_obj <- if (nrow(dds) < 1000) {
    DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
  } else {
    DESeq2::vst(dds, blind = FALSE)
  }
  pca_data <- DESeq2::plotPCA(vst_obj, intgroup = "condition", returnData = TRUE)
  percentVar <- round(100 * attr(pca_data, "percentVar"), 1)
  pca_data$name <- rownames(pca_data)
  pca_data$sample_label <- coldata$sample_label[match(pca_data$name, coldata$sample_id)]
  pca_data$percentVar1 <- percentVar[1]
  pca_data$percentVar2 <- percentVar[2]
  qc_result <- calculate_deseq2_qc(
    dds = dds, result = res, raw_counts = count_mat, coldata = coldata,
    initial_features = nrow(count_mat), min_count = min_count, input_label = "featureCounts"
  )

  list(
    de_table = res_df,
    norm_counts = norm_counts,
    vst_counts = {
      x <- as.data.frame(SummarizedExperiment::assay(vst_obj), check.names = FALSE)
      x$gene_id <- clean_gene_id(rownames(x))
      x[, c("gene_id", setdiff(names(x), "gene_id")), drop = FALSE]
    },
    pca_table = pca_data,
    all_comparisons = all_comparisons,
    summary = paste(c(
      paste0("Input: featureCounts"),
      paste0("Design formula: ", design_label),
      paste0("Contrast: ", contrast_label),
      if (isTRUE(all_vs_control)) paste0("All comparisons vs control: ", paste(setdiff(levels(coldata$condition), control), collapse = ", "), " vs ", control) else NULL,
      capture.output(summary(res))
    ), collapse = "\n"),
    design_formula = design_label,
    contrast = contrast_label,
    coldata = coldata,
    qc_result = qc_result
  )
}

run_deseq2_from_count_matrix <- function(counts_file, coldata, treatment, control, lfc_shrink = FALSE, min_count = 10,
                                         effect_col = NULL, effect_level = NULL, use_interaction = FALSE,
                                         all_vs_control = TRUE) {
  required <- c("DESeq2", "tibble")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "))

  count_mat <- read_count_matrix_file(counts_file)
  coldata <- normalize_coldata(coldata, sample_col = "sample_id", condition_col = "condition", label_col = "sample_label")
  rownames(coldata) <- coldata$sample_id
  missing_samples <- setdiff(coldata$sample_id, colnames(count_mat))
  if (length(missing_samples) > 0) {
    stop("These colData sample_id values do not match count matrix columns: ", paste(missing_samples, collapse = ", "))
  }
  count_mat <- count_mat[, coldata$sample_id, drop = FALSE]

  if (!treatment %in% coldata$condition) stop("Treatment is not present in colData condition column.")
  if (!control %in% coldata$condition) stop("Control is not present in colData condition column.")

  coldata$condition <- factor(coldata$condition)
  coldata$condition <- stats::relevel(coldata$condition, ref = control)
  design_formula <- ~ condition
  results_contrast <- c("condition", treatment, control)
  contrast_label <- paste0("condition: ", treatment, " vs ", control)
  design_label <- "~ condition"

  if (!is.null(effect_col) && nzchar(effect_col) && identical(effect_col, "condition")) {
    if (isTRUE(use_interaction)) {
      stop("Interaction requires a separate effect column in colData, not the condition column itself.")
    }
    design_label <- "~ condition"
    contrast_label <- paste0("condition: ", treatment, " vs ", control, " in a multi-level condition column")
  } else if (!is.null(effect_col) && nzchar(effect_col)) {
    if (!effect_col %in% names(coldata)) stop("Selected effect column is not present in colData.")
    effect_values <- trimws(as.character(coldata[[effect_col]]))
    effect_values[!nzchar(effect_values)] <- NA_character_
    coldata$de_effect <- factor(effect_values)
    coldata <- coldata[!is.na(coldata$de_effect), , drop = FALSE]
    if (nrow(coldata) == 0) stop("No samples remain after removing missing values from the selected effect column.")
    if (!treatment %in% coldata$condition) stop("Treatment is not present after removing missing values from the selected effect column.")
    if (!control %in% coldata$condition) stop("Control is not present after removing missing values from the selected effect column.")
    count_mat <- count_mat[, coldata$sample_id, drop = FALSE]
    if (is.null(effect_level) || !nzchar(effect_level)) {
      effect_level <- levels(coldata$de_effect)[1]
    }
    if (!effect_level %in% levels(coldata$de_effect)) stop("Selected effect level is not present in the effect column.")
    coldata$de_effect <- stats::relevel(coldata$de_effect, ref = effect_level)

    if (isTRUE(use_interaction)) {
      has_treatment_at_effect <- any(coldata$condition == treatment & coldata$de_effect == effect_level)
      has_control_at_effect <- any(coldata$condition == control & coldata$de_effect == effect_level)
      if (!has_treatment_at_effect || !has_control_at_effect) {
        stop("For the interaction test, both treatment and control must have samples at effect level '", effect_level, "'.")
      }
      design_formula <- ~ condition + de_effect + condition:de_effect
      design_label <- paste0("~ condition + ", effect_col, " + condition:", effect_col)
      contrast_label <- paste0("condition: ", treatment, " vs ", control, " at ", effect_col, " = ", effect_level, " (", effect_col, " re-leveled as reference)")
    } else {
      design_formula <- ~ condition + de_effect
      design_label <- paste0("~ condition + ", effect_col)
      contrast_label <- paste0("condition: ", treatment, " vs ", control, " adjusted for ", effect_col, " (reference: ", effect_level, ")")
    }
  }

  coldata$condition <- droplevels(coldata$condition)
  if ("de_effect" %in% names(coldata)) coldata$de_effect <- droplevels(coldata$de_effect)

  dds <- DESeq2::DESeqDataSetFromMatrix(countData = count_mat, colData = coldata, design = design_formula)
  keep <- rowSums(DESeq2::counts(dds)) >= min_count
  dds <- dds[keep, ]
  dds <- DESeq2::DESeq(dds)

  result_table_for_contrast <- function(contrast_vec) {
    res <- DESeq2::results(dds, contrast = contrast_vec, alpha = 0.05)
    if (isTRUE(lfc_shrink)) {
      if (requireNamespace("ashr", quietly = TRUE)) {
        res <- DESeq2::lfcShrink(dds, contrast = contrast_vec, res = res, type = "ashr")
      } else {
        warning("Package 'ashr' is not installed, so lfcShrink was skipped.")
      }
    }
    res_df <- as.data.frame(res)
    res_df$gene_id <- rownames(res_df)
    res_df <- tibble::as_tibble(res_df)
    if ("pvalue" %in% names(res_df)) names(res_df)[names(res_df) == "pvalue"] <- "pValue"
    res_df <- res_df[, c("gene_id", setdiff(names(res_df), "gene_id"))]
    res_df <- standardize_de_table(res_df, merge_default_description = FALSE)
    res_df[order(res_df$padj), , drop = FALSE]
  }

  res <- DESeq2::results(dds, contrast = results_contrast, alpha = 0.05)
  if (isTRUE(lfc_shrink)) {
    if (requireNamespace("ashr", quietly = TRUE)) {
      res <- DESeq2::lfcShrink(dds, contrast = results_contrast, res = res, type = "ashr")
    } else {
      warning("Package 'ashr' is not installed, so lfcShrink was skipped.")
    }
  }
  res_df <- as.data.frame(res)
  res_df$gene_id <- rownames(res_df)
  res_df <- tibble::as_tibble(res_df)
  if ("pvalue" %in% names(res_df)) names(res_df)[names(res_df) == "pvalue"] <- "pValue"
  res_df <- res_df[, c("gene_id", setdiff(names(res_df), "gene_id"))]
  res_df <- standardize_de_table(res_df, merge_default_description = FALSE)
  res_df <- res_df[order(res_df$padj), , drop = FALSE]

  all_comparisons <- NULL
  if (isTRUE(all_vs_control)) {
    comparison_levels <- setdiff(levels(coldata$condition), control)
    comparison_tables <- lapply(comparison_levels, function(level) {
      result_table_for_contrast(c("condition", level, control))
    })
    names(comparison_tables) <- paste0(comparison_levels, "_vs_", control)
    all_comparisons <- list(
      control = control,
      comparisons = comparison_levels,
      tables = comparison_tables
    )
  }

  norm_counts <- as.data.frame(DESeq2::counts(dds, normalized = TRUE))
  norm_counts$gene_id <- clean_gene_id(rownames(norm_counts))
  norm_counts <- norm_counts[, c("gene_id", setdiff(names(norm_counts), "gene_id"))]

  vst_obj <- if (nrow(dds) < 1000) {
    DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
  } else {
    DESeq2::vst(dds, blind = FALSE)
  }
  pca_data <- DESeq2::plotPCA(vst_obj, intgroup = "condition", returnData = TRUE)
  percentVar <- round(100 * attr(pca_data, "percentVar"), 1)
  pca_data$name <- rownames(pca_data)
  pca_data$sample_label <- coldata$sample_label[match(pca_data$name, coldata$sample_id)]
  pca_data$percentVar1 <- percentVar[1]
  pca_data$percentVar2 <- percentVar[2]
  qc_result <- calculate_deseq2_qc(
    dds = dds, result = res, raw_counts = count_mat, coldata = coldata,
    initial_features = nrow(count_mat), min_count = min_count, input_label = "Count matrix"
  )

  list(
    de_table = res_df,
    norm_counts = norm_counts,
    vst_counts = {
      x <- as.data.frame(SummarizedExperiment::assay(vst_obj), check.names = FALSE)
      x$gene_id <- clean_gene_id(rownames(x))
      x[, c("gene_id", setdiff(names(x), "gene_id")), drop = FALSE]
    },
    pca_table = pca_data,
    all_comparisons = all_comparisons,
    summary = paste(c(
      paste0("Input: count matrix"),
      paste0("Design formula: ", design_label),
      paste0("Contrast: ", contrast_label),
      if (isTRUE(all_vs_control)) paste0("All comparisons vs control: ", paste(setdiff(levels(coldata$condition), control), collapse = ", "), " vs ", control) else NULL,
      capture.output(summary(res))
    ), collapse = "\n"),
    design_formula = design_label,
    contrast = contrast_label,
    coldata = coldata,
    qc_result = qc_result
  )
}

deseq_comparison_significant_sets <- function(all_comparisons, alpha = 0.05, lfc_cutoff = 1,
                                             direction_filters = NULL, p_col = "padj") {
  if (is.null(all_comparisons) || is.null(all_comparisons$tables) || length(all_comparisons$tables) == 0) {
    return(list())
  }
  Map(function(tbl, comparison_name) {
    direction <- direction_filters[[comparison_name]] %||% "all"
    if (!direction %in% c("all", "up", "down")) direction <- "all"
    tbl <- classify_de(tbl, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
    classes <- if (identical(direction, "all")) c("up", "down") else direction
    sort(unique(tbl$gene_id[tbl$DE_class %in% classes]))
  }, all_comparisons$tables, names(all_comparisons$tables))
}

make_comparison_venn_plot <- function(sig_sets, max_sets = 5, title = "Shared significant genes",
                                      fill_palette = "default", line_color = "#404040",
                                      selected_comparison = NULL, font_family = "serif") {
  sig_sets <- sig_sets[!vapply(sig_sets, is.null, logical(1))]
  if (length(sig_sets) == 0) {
    return(
      ggplot2::ggplot() +
        plot_theme_choice("void", base_size = 12, font_family = font_family) +
        ggplot2::annotate("text", x = 0, y = 0, label = "No all-vs-control comparisons available.", size = 4, family = font_family)
    )
  }
  sig_sets <- lapply(sig_sets, function(x) unique(as.character(x[!is.na(x) & nzchar(x)])))
  total_sets <- length(sig_sets)
  if (!is.null(selected_comparison) && nzchar(selected_comparison) && selected_comparison %in% names(sig_sets)) {
    other_names <- setdiff(names(sig_sets), selected_comparison)
    sig_sets <- sig_sets[c(selected_comparison, other_names)]
  }
  if (total_sets > max_sets) sig_sets <- sig_sets[seq_len(max_sets)]
  n <- length(sig_sets)
  raw_set_names <- names(sig_sets)
  set_names <- raw_set_names
  set_names <- gsub("_vs_", " vs ", set_names, fixed = TRUE)
  set_names <- gsub("_", " ", set_names, fixed = TRUE)
  subtitle <- NULL

  circle_df <- function(cx, cy, r, id, n_points = 240) {
    theta <- seq(0, 2 * pi, length.out = n_points)
    data.frame(x = cx + r * cos(theta), y = cy + r * sin(theta), id = id)
  }

  if (is.null(font_family) || !nzchar(font_family)) font_family <- "serif"
  if (is.null(fill_palette) || !nzchar(fill_palette) || fill_palette == "default") {
    cols <- rep("#FFFFFF", n)
    selected_idx <- match(selected_comparison, raw_set_names)
    if (!is.na(selected_idx)) cols[selected_idx] <- "#F28E2B"
  } else {
    cols <- pca_palette_values(n, fill_palette)
    if (is.null(cols)) cols <- c("#B2182B", "#2166AC", "#4D9221")[seq_len(n)]
  }
  line_color <- if (is.null(line_color) || !nzchar(line_color)) "#404040" else line_color
  if (n > 3) {
    if (!requireNamespace("VennDiagram", quietly = TRUE)) {
      return(
        ggplot2::ggplot() +
          plot_theme_choice("void", base_size = 12, font_family = font_family) +
          ggplot2::annotate("text", x = 0, y = 0, label = "Install the VennDiagram package to show 4-5 comparisons.", size = 4, family = font_family)
      )
    }
    if (requireNamespace("futile.logger", quietly = TRUE)) {
      futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")
    }
    names(sig_sets) <- set_names
    venn_grob <- VennDiagram::venn.diagram(
      x = sig_sets,
      filename = NULL,
      disable.logging = TRUE,
      main = title,
      main.cex = 1.25,
      main.fontfamily = font_family,
      main.fontface = "bold",
      fill = cols,
      alpha = ifelse(cols == "#FFFFFF", 0.92, 0.58),
      col = rep(line_color, n),
      lwd = rep(1.5, n),
      cex = 0.95,
      fontfamily = font_family,
      fontface = "bold",
      cat.cex = 1.22,
      cat.fontfamily = font_family,
      cat.fontface = "plain",
      cat.col = rep("black", n),
      margin = 0.08
    )
    grid::grid.newpage()
    grid::grid.draw(venn_grob)
    return(invisible(venn_grob))
  }
  if (n == 1) {
    circles <- circle_df(0, 0, 1, set_names[1])
    ggplot2::ggplot(circles, ggplot2::aes(x, y, group = id)) +
      ggplot2::geom_polygon(fill = cols[1], alpha = 0.28, color = line_color, linewidth = 0.9) +
      ggplot2::annotate("text", x = 0, y = 0, label = length(sig_sets[[1]]), size = 5.8, fontface = "bold", family = font_family) +
      ggplot2::annotate("text", x = 0, y = 1.25, label = set_names[1], size = 4.1, family = font_family) +
      ggplot2::coord_fixed(xlim = c(-1.5, 1.5), ylim = c(-1.4, 1.5), clip = "off") +
      plot_theme_choice("void", base_size = 12, font_family = font_family) +
      ggplot2::labs(title = title, subtitle = subtitle)
  } else if (n == 2) {
    a <- sig_sets[[1]]
    b <- sig_sets[[2]]
    counts <- c(
      a_only = length(setdiff(a, b)),
      both = length(intersect(a, b)),
      b_only = length(setdiff(b, a))
    )
    circles <- rbind(circle_df(-0.55, 0, 1, set_names[1]), circle_df(0.55, 0, 1, set_names[2]))
    ggplot2::ggplot(circles, ggplot2::aes(x, y, group = id, fill = id)) +
      ggplot2::geom_polygon(alpha = 0.28, color = line_color, linewidth = 0.9) +
      ggplot2::scale_fill_manual(values = stats::setNames(cols[1:2], set_names)) +
      ggplot2::annotate("text", x = -0.82, y = 0, label = counts["a_only"], size = 4.9, fontface = "bold", family = font_family) +
      ggplot2::annotate("text", x = 0, y = 0, label = counts["both"], size = 4.9, fontface = "bold", family = font_family) +
      ggplot2::annotate("text", x = 0.82, y = 0, label = counts["b_only"], size = 4.9, fontface = "bold", family = font_family) +
      ggplot2::annotate("text", x = -0.85, y = 1.22, label = set_names[1], size = 4.0, family = font_family) +
      ggplot2::annotate("text", x = 0.85, y = 1.22, label = set_names[2], size = 4.0, family = font_family) +
      ggplot2::coord_fixed(xlim = c(-1.75, 1.75), ylim = c(-1.25, 1.45), clip = "off") +
      plot_theme_choice("void", base_size = 12, font_family = font_family) +
      ggplot2::theme(legend.position = "none") +
      ggplot2::labs(title = title, subtitle = subtitle)
  } else {
    a <- sig_sets[[1]]
    b <- sig_sets[[2]]
    c <- sig_sets[[3]]
    ab <- intersect(a, b)
    ac <- intersect(a, c)
    bc <- intersect(b, c)
    abc <- Reduce(intersect, sig_sets[1:3])
    counts <- c(
      a_only = length(setdiff(a, union(b, c))),
      b_only = length(setdiff(b, union(a, c))),
      c_only = length(setdiff(c, union(a, b))),
      ab_only = length(setdiff(ab, c)),
      ac_only = length(setdiff(ac, b)),
      bc_only = length(setdiff(bc, a)),
      abc = length(abc)
    )
    circles <- rbind(
      circle_df(-0.55, 0.25, 1, set_names[1]),
      circle_df(0.55, 0.25, 1, set_names[2]),
      circle_df(0, -0.58, 1, set_names[3])
    )
    ggplot2::ggplot(circles, ggplot2::aes(x, y, group = id, fill = id)) +
      ggplot2::geom_polygon(alpha = 0.26, color = line_color, linewidth = 0.9) +
      ggplot2::scale_fill_manual(values = stats::setNames(cols[1:3], set_names)) +
      ggplot2::annotate("text", x = -1.05, y = 0.35, label = counts["a_only"], size = 4.3, fontface = "bold", family = font_family) +
      ggplot2::annotate("text", x = 1.05, y = 0.35, label = counts["b_only"], size = 4.3, fontface = "bold", family = font_family) +
      ggplot2::annotate("text", x = 0, y = -1.05, label = counts["c_only"], size = 4.3, fontface = "bold", family = font_family) +
      ggplot2::annotate("text", x = 0, y = 0.55, label = counts["ab_only"], size = 4.3, fontface = "bold", family = font_family) +
      ggplot2::annotate("text", x = -0.45, y = -0.28, label = counts["ac_only"], size = 4.3, fontface = "bold", family = font_family) +
      ggplot2::annotate("text", x = 0.45, y = -0.28, label = counts["bc_only"], size = 4.3, fontface = "bold", family = font_family) +
      ggplot2::annotate("text", x = 0, y = 0.02, label = counts["abc"], size = 4.5, fontface = "bold", family = font_family) +
      ggplot2::annotate("text", x = -1.05, y = 1.35, label = set_names[1], size = 3.8, family = font_family) +
      ggplot2::annotate("text", x = 1.05, y = 1.35, label = set_names[2], size = 3.8, family = font_family) +
      ggplot2::annotate("text", x = 0, y = -1.85, label = set_names[3], size = 3.8, family = font_family) +
      ggplot2::coord_fixed(xlim = c(-1.8, 1.8), ylim = c(-1.95, 1.55), clip = "off") +
      plot_theme_choice("void", base_size = 12, font_family = font_family) +
      ggplot2::theme(legend.position = "none") +
      ggplot2::labs(title = title, subtitle = subtitle)
  }
}

detect_go_bp_col <- function(df) {
  nms <- names(df)
  low <- tolower(nms)
  exact <- which(low %in% c("go.biological.process", "gene.ontology..biological.process.", "gene_ontology_biological_process", "go_bp", "go.biological_process"))
  if (length(exact)) return(nms[exact[1]])
  hit <- grep("go.*biological.*process|biological.*process|go_bp", low)
  if (length(hit)) return(nms[hit[1]])
  NULL
}
go_term_ontology <- function(go_ids) {
  go_ids <- toupper(trimws(as.character(go_ids)))
  vapply(go_ids, function(go_id) {
    tryCatch(GO.db::GOTERM[[go_id]]@Ontology, error = function(e) NA_character_)
  }, character(1), USE.NAMES = FALSE)
}

normalize_custom_go_mapping <- function(go_map) {
  if (is.null(go_map)) return(NULL)
  go_map <- as.data.frame(go_map, check.names = FALSE)
  if (ncol(go_map) < 2) {
    stop("Custom GO table must contain at least two columns: gene ID and GO IDs.")
  }

  gene_ids <- clean_gene_id(go_map[[1]])
  go_text <- as.character(go_map[[2]])
  split_go <- strsplit(go_text, ";", fixed = TRUE)
  counts <- lengths(split_go)
  out <- data.frame(
    gene_id = rep(gene_ids, counts),
    GO_ID = toupper(trimws(unlist(split_go, use.names = FALSE))),
    stringsAsFactors = FALSE
  )
  out$gene_id <- clean_gene_id(out$gene_id)
  out$.go_lookup_key <- clean_gene_id(out$gene_id)
  out <- out[!is.na(out$.go_lookup_key) & nzchar(out$.go_lookup_key) &
               !is.na(out$GO_ID) & grepl("^GO:[0-9]{7}$", out$GO_ID), , drop = FALSE]
  out <- out[!duplicated(out[, c(".go_lookup_key", "GO_ID"), drop = FALSE]), , drop = FALSE]
  if (nrow(out) == 0) {
    stop("No valid GO annotations were found. GO IDs must look like GO:0000000 and multiple IDs must be separated by semicolons.")
  }
  rownames(out) <- NULL
  out
}

load_custom_go_mapping <- function(path, source_name = path) {
  normalize_custom_go_mapping(read_any_table(path, source_name = source_name))
}

custom_go_mapping_for_ontology <- function(custom_go_map, ontology = "BP") {
  if (is.null(custom_go_map) || nrow(custom_go_map) == 0) {
    stop("Upload a custom GO annotation table before running GO analysis with the uploaded-table source.")
  }
  if (!requireNamespace("GO.db", quietly = TRUE)) stop("Package GO.db is required for custom GO table ontology filtering.")
  custom_go_map <- normalize_custom_go_mapping(custom_go_map)
  custom_go_map$Ontology <- go_term_ontology(custom_go_map$GO_ID)
  custom_go_map <- custom_go_map[!is.na(custom_go_map$Ontology) & custom_go_map$Ontology == ontology, , drop = FALSE]
  if (nrow(custom_go_map) == 0) {
    stop("No ", ontology, " GO annotations were found in the uploaded custom GO table.")
  }
  custom_go_map
}

add_go_bp_column <- function(df, orgdb = "org.At.tair.db", keytype = "TAIR") {
  bp_col <- detect_go_bp_col(df)
  if (!is.null(bp_col)) {
    df$GO_BP_terms <- as.character(df[[bp_col]])
    return(df)
  }
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) || !requireNamespace(orgdb, quietly = TRUE)) {
    df$GO_BP_terms <- NA_character_
    return(df)
  }
  orgdb_obj <- get(orgdb, envir = asNamespace(orgdb))
  df$.go_lookup_key <- normalize_orgdb_gene_keys(df$gene_id, orgdb = orgdb, keytype = keytype)
  genes <- unique(df$.go_lookup_key)
  genes <- genes[!is.na(genes) & nzchar(genes)]
  annot <- AnnotationDbi::select(orgdb_obj, keys = genes, keytype = keytype, columns = c("GO", "ONTOLOGY"))
  annot <- annot[!is.na(annot$GO) & annot$ONTOLOGY == "BP", , drop = FALSE]
  collapsed <- stats::aggregate(stats::as.formula(paste("GO ~", keytype)), data = annot, FUN = function(x) paste(unique(x), collapse = "; "))
  names(collapsed) <- c(".go_lookup_key", "GO_BP_terms")
  df$.annotation_row <- seq_len(nrow(df))
  df <- merge(df, collapsed, by = ".go_lookup_key", all.x = TRUE, sort = FALSE)
  df <- df[order(df$.annotation_row), , drop = FALSE]
  df$.annotation_row <- NULL
  df$.go_lookup_key <- NULL
  rownames(df) <- NULL
  df
}

run_topgo_enrichment <- function(de_df, direction = c("up", "down", "all"), ontology = "BP", alpha = 0.05, lfc_cutoff = 1,
                                 p_cutoff = 0.01, algorithm = "weight01", statistic = "fisher",
                                 orgdb = "org.At.tair.db", topgo_id = "entrez", keytype = NULL,
                                 custom_go_map = NULL, p_col = "padj") {
  direction <- match.arg(direction)
  required <- if (is.null(custom_go_map)) c("topGO", "GO.db", "AnnotationDbi", orgdb) else c("topGO", "GO.db")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "))
  suppressPackageStartupMessages(library(topGO))
  suppressPackageStartupMessages(library(GO.db))
  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)

  if (!is.null(custom_go_map)) {
    bg <- unique(clean_gene_id(de_df$gene_id))
    bg <- bg[!is.na(bg) & nzchar(bg)]
    if (direction == "up") interesting <- unique(de_df$gene_id[de_df$DE_class == "up"])
    if (direction == "down") interesting <- unique(de_df$gene_id[de_df$DE_class == "down"])
    if (direction == "all") interesting <- unique(de_df$gene_id[de_df$DE_class %in% c("up", "down")])
    interesting <- intersect(clean_gene_id(interesting), bg)
    if (length(interesting) < 2) stop("Too few significant genes for GO enrichment in this direction.")

    annot <- custom_go_mapping_for_ontology(custom_go_map, ontology = ontology)
    annot <- annot[annot$.go_lookup_key %in% bg, , drop = FALSE]
    if (nrow(annot) == 0) {
      stop("No ", ontology, " GO annotations from the uploaded table matched the loaded genes.")
    }
    gene2go <- split(as.character(annot$GO_ID), as.character(annot$.go_lookup_key))

    geneList <- factor(as.integer(bg %in% interesting))
    names(geneList) <- bg
    GOdata <- methods::new("topGOdata", ontology = ontology, allGenes = geneList,
                           geneSelectionFun = function(x) x == 1,
                           annot = get("annFUN.gene2GO", envir = asNamespace("topGO")), gene2GO = gene2go)
    result <- topGO::runTest(GOdata, algorithm = algorithm, statistic = statistic)
    all_res <- topGO::GenTable(GOdata, pValue = result, topNodes = length(result@score))
    all_res$pValue_num <- as_numeric_p(all_res$pValue)
    all_res$Significant <- suppressWarnings(as.numeric(all_res$Significant))
    all_res$Expected <- suppressWarnings(as.numeric(all_res$Expected))
    all_res$FoldEnrichment <- all_res$Significant / pmax(all_res$Expected, 1e-12)
    all_res$Direction <- direction
    all_res$Ontology <- ontology
    all_res$Annotation_source <- "Uploaded GO table"
    all_res <- all_res[order(all_res$pValue_num), , drop = FALSE]
    sig <- all_res[!is.na(all_res$pValue_num) & all_res$pValue_num <= p_cutoff, , drop = FALSE]
    return(sig)
  }

  keytype <- toupper(keytype %||% switch(tolower(topgo_id %||% "entrez"),
    entrez = "ENTREZID",
    symbol = "SYMBOL",
    ensembl = "ENSEMBL",
    refseq = "REFSEQ",
    alias = "ALIAS",
    genename = "GENENAME",
    "ENTREZID"
  ))
  orgdb_obj <- getExportedValue(orgdb, orgdb)
  available_keytypes <- AnnotationDbi::keytypes(orgdb_obj)
  if (!keytype %in% available_keytypes) {
    stop("Gene ID type '", keytype, "' is not available in ", orgdb,
         ". Available key types: ", paste(available_keytypes, collapse = ", "))
  }
  available_columns <- AnnotationDbi::columns(orgdb_obj)
  go_col <- if ("GOALL" %in% available_columns) "GOALL" else "GO"
  ontology_col <- if ("ONTOLOGYALL" %in% available_columns) "ONTOLOGYALL" else "ONTOLOGY"
  bg <- unique(normalize_orgdb_gene_keys(de_df$gene_id, orgdb = orgdb, keytype = keytype))
  if (direction == "up") interesting <- unique(de_df$gene_id[de_df$DE_class == "up"])
  if (direction == "down") interesting <- unique(de_df$gene_id[de_df$DE_class == "down"])
  if (direction == "all") interesting <- unique(de_df$gene_id[de_df$DE_class %in% c("up", "down")])
  interesting <- intersect(normalize_orgdb_gene_keys(interesting, orgdb = orgdb, keytype = keytype), bg)
  if (length(interesting) < 2) stop("Too few significant genes for GO enrichment in this direction.")
  annot <- AnnotationDbi::select(orgdb_obj, keys = bg, keytype = keytype, columns = c(go_col, ontology_col))
  annot <- annot[!is.na(annot[[go_col]]) & annot[[ontology_col]] == ontology, , drop = FALSE]
  if (nrow(annot) == 0) {
    stop("No ", ontology, " GO annotations found for the loaded genes using ", orgdb, " key type ", keytype, ".")
  }
  annot <- annot[!duplicated(annot[, c(keytype, go_col)]), c(keytype, go_col), drop = FALSE]
  gene2go <- split(as.character(annot[[go_col]]), as.character(annot[[keytype]]))

  geneList <- factor(as.integer(bg %in% interesting))
  names(geneList) <- bg
  GOdata <- methods::new("topGOdata", ontology = ontology, allGenes = geneList,
                         geneSelectionFun = function(x) x == 1,
                         annot = get("annFUN.gene2GO", envir = asNamespace("topGO")), gene2GO = gene2go)
  result <- topGO::runTest(GOdata, algorithm = algorithm, statistic = statistic)
  all_res <- topGO::GenTable(GOdata, pValue = result, topNodes = length(result@score))
  all_res$pValue_num <- as_numeric_p(all_res$pValue)
  all_res$Significant <- suppressWarnings(as.numeric(all_res$Significant))
  all_res$Expected <- suppressWarnings(as.numeric(all_res$Expected))
  all_res$FoldEnrichment <- all_res$Significant / pmax(all_res$Expected, 1e-12)
  all_res$Direction <- direction
  all_res$Ontology <- ontology
  all_res$Annotation_source <- orgdb
  all_res <- all_res[order(all_res$pValue_num), , drop = FALSE]
  sig <- all_res[!is.na(all_res$pValue_num) & all_res$pValue_num <= p_cutoff, , drop = FALSE]
  sig
}

parse_go_ids <- function(go_ids) {
  go_ids <- trimws(unlist(strsplit(as.character(go_ids %||% ""), ",|;|\\s+")))
  go_ids <- toupper(unique(go_ids[!is.na(go_ids) & nzchar(go_ids)]))
  go_ids <- go_ids[grepl("^GO:[0-9]{7}$", go_ids)]
  if (length(go_ids) == 0) stop("Enter at least one GO ID, for example GO:0008150.")
  go_ids
}

make_go_gene_table <- function(de_df, go_ids, ontology = "BP", orgdb = "org.At.tair.db",
                               keytype = "TAIR", alpha = 0.05, lfc_cutoff = 1,
                               custom_go_map = NULL, p_col = "padj") {
  go_ids <- parse_go_ids(go_ids)
  ontology <- toupper(as.character(ontology %||% "ALL"))
  filter_ontology <- length(ontology) == 1 && ontology %in% c("BP", "MF", "CC")
  required <- if (is.null(custom_go_map)) c("AnnotationDbi", "GO.db", orgdb) else "GO.db"
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "))

  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)

  if (!is.null(custom_go_map)) {
    de_df$.go_lookup_key <- clean_gene_id(de_df$gene_id)
    lookup_keys <- unique(de_df$.go_lookup_key)
    lookup_keys <- lookup_keys[!is.na(lookup_keys) & nzchar(lookup_keys)]
    if (length(lookup_keys) == 0) stop("No usable gene IDs were found for GO matching.")

    annot <- if (filter_ontology) {
      custom_go_mapping_for_ontology(custom_go_map, ontology = ontology)
    } else {
      normalize_custom_go_mapping(custom_go_map)
    }
    annot <- annot[annot$.go_lookup_key %in% lookup_keys & annot$GO_ID %in% go_ids, c(".go_lookup_key", "GO_ID"), drop = FALSE]
    if (nrow(annot) == 0) return(data.frame())
    annot <- annot[!duplicated(annot[, c(".go_lookup_key", "GO_ID"), drop = FALSE]), , drop = FALSE]

    term_map <- tryCatch({
      ids <- unique(annot$GO_ID)
      stats::setNames(vapply(ids, go_term_title, character(1)), ids)
    }, error = function(e) character())

    out <- merge(de_df, annot, by = ".go_lookup_key", all.x = FALSE, sort = FALSE)
    out$GO_term <- unname(term_map[as.character(out$GO_ID)])
    out$GO_term[is.na(out$GO_term) | !nzchar(out$GO_term)] <- out$GO_ID[is.na(out$GO_term) | !nzchar(out$GO_term)]
    out$.go_lookup_key <- NULL
    out <- out[order(out$GO_ID, out$padj, out$pValue, na.last = TRUE), , drop = FALSE]
    out <- out[!duplicated(out[, intersect(c("gene_id", "GO_ID"), names(out)), drop = FALSE]), , drop = FALSE]
    rownames(out) <- NULL
    return(out)
  }

  keytype <- toupper(keytype %||% "TAIR")
  orgdb_obj <- getExportedValue(orgdb, orgdb)
  available_keytypes <- AnnotationDbi::keytypes(orgdb_obj)
  if (!keytype %in% available_keytypes) {
    stop("Gene ID type '", keytype, "' is not available in ", orgdb,
         ". Available key types: ", paste(available_keytypes, collapse = ", "))
  }

  available_columns <- AnnotationDbi::columns(orgdb_obj)
  go_col <- if ("GOALL" %in% available_columns) "GOALL" else "GO"
  ontology_col <- if ("ONTOLOGYALL" %in% available_columns) "ONTOLOGYALL" else "ONTOLOGY"
  de_df$.go_lookup_key <- normalize_orgdb_gene_keys(de_df$gene_id, orgdb = orgdb, keytype = keytype)
  lookup_keys <- unique(de_df$.go_lookup_key)
  lookup_keys <- lookup_keys[!is.na(lookup_keys) & nzchar(lookup_keys)]
  if (length(lookup_keys) == 0) stop("No usable gene IDs were found for GO matching.")

  annot <- AnnotationDbi::select(orgdb_obj, keys = lookup_keys, keytype = keytype, columns = c(go_col, ontology_col))
  keep_annot <- !is.na(annot[[go_col]]) & annot[[go_col]] %in% go_ids
  if (filter_ontology) keep_annot <- keep_annot & annot[[ontology_col]] == ontology
  annot <- annot[keep_annot, , drop = FALSE]
  if (nrow(annot) == 0) return(data.frame())
  annot <- annot[!duplicated(annot[, c(keytype, go_col)]), c(keytype, go_col), drop = FALSE]
  names(annot) <- c(".go_lookup_key", "GO_ID")

  term_map <- tryCatch({
    terms <- AnnotationDbi::select(GO.db::GO.db, keys = unique(annot$GO_ID), keytype = "GOID", columns = "TERM")
    terms <- terms[!is.na(terms$GOID), , drop = FALSE]
    stats::setNames(as.character(terms$TERM), as.character(terms$GOID))
  }, error = function(e) character())

  out <- merge(de_df, annot, by = ".go_lookup_key", all.x = FALSE, sort = FALSE)
  out$GO_term <- unname(term_map[as.character(out$GO_ID)])
  out$GO_term[is.na(out$GO_term) | !nzchar(out$GO_term)] <- out$GO_ID[is.na(out$GO_term) | !nzchar(out$GO_term)]
  out$.go_lookup_key <- NULL
  out <- out[order(out$GO_ID, out$padj, out$pValue, na.last = TRUE), , drop = FALSE]
  out <- out[!duplicated(out[, intersect(c("gene_id", "GO_ID"), names(out)), drop = FALSE]), , drop = FALSE]
  rownames(out) <- NULL
  out
}

make_go_bubble_plot <- function(go_df, title = "GO enrichment", top_n = 20, direction = NULL, point_alpha = 0.82,
                                color_up = "#B2182B", color_down = "#2166AC", color_all = "#e6ac6a",
                                plot_theme = "classic", font_family = "serif") {
  if (is.null(go_df) || nrow(go_df) == 0) stop("No GO terms to plot.")
  go_df <- go_df[order(go_df$pValue_num), , drop = FALSE]
  go_df <- head(go_df, top_n)
  go_df$Term_short <- stringr::str_trunc(go_df$Term, 75)
  go_df$neg_log10_p <- -log10(pmax(go_df$pValue_num, .Machine$double.xmin))
  high_col <- color_up
  if (!is.null(direction)) {
    dir_low <- tolower(direction)
    if (dir_low == "down") high_col <- color_down
    if (dir_low == "all") high_col <- color_all
  }
  ggplot2::ggplot(go_df, ggplot2::aes(x = FoldEnrichment, y = stats::reorder(Term_short, FoldEnrichment))) +
    ggplot2::geom_point(ggplot2::aes(size = Significant, color = neg_log10_p), alpha = point_alpha) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::scale_color_gradient(low = "#979797", high = high_col) +
    ggplot2::labs(x = "Fold enrichment", y = NULL, size = "Genes", color = "-log10(p)", title = title)
}

normalize_msigdb_gene_ids <- function(x, keytype = "SYMBOL") {
  x <- trimws(as.character(x))
  x <- sub("\\.0$", "", x)
  if (is.null(keytype)) keytype <- "SYMBOL"
  keytype <- toupper(keytype)
  if (keytype %in% c("SYMBOL", "TAIR", "ENSEMBL")) x <- toupper(x)
  x[!is.na(x) & nzchar(x)]
}

msigdb_gene_column <- function(msig_df, keytype = "SYMBOL") {
  if (is.null(keytype)) keytype <- "SYMBOL"
  keytype <- toupper(keytype)
  candidates <- switch(keytype,
    ENTREZID = c("ncbi_gene", "entrez_gene", "db_ncbi_gene", "db_entrez_gene"),
    ENSEMBL = c("ensembl_gene", "db_ensembl_gene"),
    TAIR = c("gene_symbol", "db_gene_symbol", "human_gene_symbol"),
    c("gene_symbol", "db_gene_symbol", "human_gene_symbol")
  )
  hit <- intersect(candidates, names(msig_df))
  if (length(hit) == 0) {
    stop("Could not find a matching MSigDB gene ID column for Gene ID type '", keytype, "'. Available columns: ", paste(names(msig_df), collapse = ", "))
  }
  hit[1]
}

load_msigdb_hallmark_sets <- function(species = "Homo sapiens", keytype = "SYMBOL") {
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("Package 'msigdbr' is required for MSigDB/Hallmark analysis. Run install.bat or install the msigdbr package.")
  }
  if (is.null(species)) species <- "Homo sapiens"
  species <- trimws(species)
  if (!nzchar(species)) species <- "Homo sapiens"
  msig <- tryCatch(
    msigdbr::msigdbr(species = species, collection = "H"),
    error = function(e) suppressWarnings(msigdbr::msigdbr(species = species, category = "H"))
  )
  if (is.null(msig) || nrow(msig) == 0) stop("No MSigDB Hallmark sets were found for species: ", species)
  id_col <- msigdb_gene_column(msig, keytype)
  msig$analysis_gene_id <- normalize_msigdb_gene_ids(msig[[id_col]], keytype)
  msig <- msig[!is.na(msig$analysis_gene_id) & msig$analysis_gene_id != "", , drop = FALSE]
  split(msig$analysis_gene_id, msig$gs_name)
}

run_msigdb_hallmark_enrichment <- function(de_df, direction = c("up", "down", "all"),
                                           species = "Homo sapiens", keytype = "SYMBOL",
                                           alpha = 0.05, lfc_cutoff = 1,
                                           min_set_size = 5, max_set_size = 500,
                                           p_adjust_method = "BH", p_col = "padj") {
  direction <- match.arg(direction)
  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  universe <- unique(normalize_msigdb_gene_ids(de_df$gene_id, keytype))
  universe <- universe[!is.na(universe) & nzchar(universe)]
  if (length(universe) < 5) stop("Too few background genes after applying Gene ID type '", keytype, "'.")

  if (direction == "up") interesting <- de_df$gene_id[de_df$DE_class == "up"]
  if (direction == "down") interesting <- de_df$gene_id[de_df$DE_class == "down"]
  if (direction == "all") interesting <- de_df$gene_id[de_df$DE_class %in% c("up", "down")]
  interesting <- intersect(unique(normalize_msigdb_gene_ids(interesting, keytype)), universe)
  if (length(interesting) < 2) stop("Too few significant genes for MSigDB/Hallmark enrichment in this direction.")

  sets <- load_msigdb_hallmark_sets(species = species, keytype = keytype)
  rows <- lapply(names(sets), function(gs_name) {
    set_genes <- intersect(unique(sets[[gs_name]]), universe)
    set_size <- length(set_genes)
    if (set_size < min_set_size || set_size > max_set_size) return(NULL)
    a <- length(intersect(set_genes, interesting))
    b <- set_size - a
    c <- length(setdiff(interesting, set_genes))
    d <- max(length(universe) - a - b - c, 0)
    ft <- stats::fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE), alternative = "greater")
    data.frame(
      Hallmark = gs_name,
      Term = gsub("_", " ", sub("^HALLMARK_", "", gs_name)),
      Direction = direction,
      Gene_ID_type = toupper(keytype),
      Species = species,
      Significant_in_set = a,
      Set_size = set_size,
      Significant_total = length(interesting),
      Background_total = length(universe),
      FoldEnrichment = (a / max(length(interesting), 1)) / (set_size / max(length(universe), 1)),
      pValue = ft$p.value,
      Genes = paste(sort(intersect(set_genes, interesting)), collapse = "; "),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(out) || nrow(out) == 0) stop("No Hallmark gene sets overlap the loaded DE table after size filtering.")
  out$pAdjusted <- stats::p.adjust(out$pValue, method = p_adjust_method)
  out <- out[order(out$pAdjusted, out$pValue), , drop = FALSE]
  rownames(out) <- NULL
  out
}

parse_hallmark_ids <- function(hallmark_ids) {
  hallmark_ids <- trimws(unlist(strsplit(as.character(hallmark_ids %||% ""), ",|;")))
  hallmark_ids <- toupper(unique(hallmark_ids[!is.na(hallmark_ids) & nzchar(hallmark_ids)]))
  hallmark_ids <- gsub("[^A-Z0-9]+", "_", hallmark_ids)
  hallmark_ids <- gsub("^_+|_+$", "", hallmark_ids)
  hallmark_ids <- ifelse(grepl("^HALLMARK_", hallmark_ids), hallmark_ids, paste0("HALLMARK_", hallmark_ids))
  if (length(hallmark_ids) == 0) stop("Enter at least one Hallmark code.")
  hallmark_ids
}

make_msigdb_hallmark_gene_table <- function(de_df, hallmark_ids, species = "Homo sapiens",
                                            keytype = "SYMBOL", alpha = 0.05, lfc_cutoff = 1, p_col = "padj") {
  hallmark_ids <- parse_hallmark_ids(hallmark_ids)
  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  de_df$.hallmark_lookup_key <- normalize_msigdb_gene_ids(de_df$gene_id, keytype)
  de_df <- de_df[!is.na(de_df$.hallmark_lookup_key) & nzchar(de_df$.hallmark_lookup_key), , drop = FALSE]
  if (nrow(de_df) == 0) stop("No usable gene IDs were found for Hallmark matching.")

  sets <- load_msigdb_hallmark_sets(species = species, keytype = keytype)
  known_codes <- names(sets)
  rows <- lapply(hallmark_ids, function(code) {
    hit <- known_codes[toupper(known_codes) == toupper(code)]
    if (length(hit) == 0) return(NULL)
    hallmark_id <- hit[1]
    set_genes <- unique(sets[[hallmark_id]])
    sub <- de_df[de_df$.hallmark_lookup_key %in% set_genes, , drop = FALSE]
    if (nrow(sub) == 0) return(NULL)
    sub$Hallmark <- hallmark_id
    sub$Hallmark_term <- gsub("_", " ", sub("^HALLMARK_", "", hallmark_id))
    sub$Hallmark_set_size <- length(set_genes)
    sub
  })
  out <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(out) || nrow(out) == 0) return(data.frame())
  out$.hallmark_lookup_key <- NULL
  out <- out[order(out$Hallmark, out$padj, out$pValue, na.last = TRUE), , drop = FALSE]
  out <- out[!duplicated(out[, intersect(c("gene_id", "Hallmark"), names(out)), drop = FALSE]), , drop = FALSE]
  rownames(out) <- NULL
  out
}

make_msigdb_hallmark_plot <- function(msig_df, title = "MSigDB Hallmark enrichment", top_n = 20, point_alpha = 0.82,
                                      color_up = "#B2182B", color_down = "#2166AC", color_all = "#e6ac6a",
                                      plot_theme = "classic", font_family = "serif") {
  if (is.null(msig_df) || nrow(msig_df) == 0) stop("No Hallmark terms to plot.")
  msig_df <- msig_df[order(msig_df$pAdjusted, msig_df$pValue), , drop = FALSE]
  msig_df <- head(msig_df, top_n)
  msig_df$Term_short <- stringr::str_trunc(msig_df$Term, 70)
  msig_df$neg_log10_padj <- -log10(pmax(msig_df$pAdjusted, .Machine$double.xmin))
  direction <- unique(tolower(msig_df$Direction))
  high_col <- color_up
  if (length(direction) == 1 && direction == "down") high_col <- color_down
  if (length(direction) == 1 && direction == "all") high_col <- color_all
  ggplot2::ggplot(msig_df, ggplot2::aes(x = FoldEnrichment, y = stats::reorder(Term_short, FoldEnrichment))) +
    ggplot2::geom_point(ggplot2::aes(size = Significant_in_set, color = neg_log10_padj), alpha = point_alpha) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::scale_color_gradient(low = "#979797", high = high_col) +
    ggplot2::labs(x = "Fold enrichment", y = NULL, size = "Genes", color = "-log10(FDR)", title = title)
}

pmn_builtin_catalog <- function() {
  data.frame(
    tax_id = c(
      3702, 4577, 3847, 39947, 4530, 4081, 4113, 3694, 3880, 29760,
      15368, 4558, 4555, 4556, 3659, 3661, 3983, 29780, 4615, 3711,
      3712, 3708, 4097, 42345, 3641, 3635, 29730, 29729, 4553, 4565,
      3760, 49390, 214687, 29760, 4087, 29760
    ),
    species = c(
      "Arabidopsis thaliana", "Zea mays", "Glycine max", "Oryza sativa japonica",
      "Oryza sativa", "Solanum lycopersicum", "Solanum tuberosum",
      "Populus trichocarpa", "Medicago truncatula", "Vitis vinifera",
      "Brachypodium distachyon", "Sorghum bicolor", "Setaria italica",
      "Setaria viridis", "Cucumis sativus", "Cucumis melo", "Ricinus communis",
      "Manihot esculenta", "Musa acuminata", "Brassica rapa", "Brassica oleracea",
      "Brassica napus", "Nicotiana tabacum", "Helianthus annuus",
      "Theobroma cacao", "Gossypium raimondii", "Fragaria vesca",
      "Fragaria x ananassa", "Secale cereale", "Triticum aestivum",
      "Prunus persica", "Malus domestica", "Citrus sinensis", "Vitis vinifera",
      "Capsicum annuum", "Vitis vinifera"
    ),
    cyc_db = c(
      "AraCyc", "CornCyc", "SoyCyc", "OryzaCyc", "OryzaCyc", "TomatoCyc",
      "PotatoCyc", "PoplarCyc", "MtruncatulaCyc", "GrapeCyc",
      "BrachypodiumCyc", "SorghumbicolorCyc", "SetariaCyc", "SviridisCyc",
      "CucumberCyc", "MuskmelonCyc", "CastorbeanCyc", "CassavaCyc",
      "BananaCyc", "Brapa_fpscCyc", "Boleracea_oleraceaCyc", "OilseedrapeCyc",
      "Ntabacum_tn90Cyc", "SunflowerCyc", "CocoaCyc", "GraimondiiCyc",
      "Fvesca_vescaCyc", "StrawberryCyc", "RyeCyc", "BreadwheatCyc",
      "PpersicaCyc", "MdomesticaCyc", "SweetorangeCyc", "GrapeCyc",
      "CannuumCyc", "GrapeCyc"
    ),
    stringsAsFactors = FALSE
  )
}

pmn_catalog_choices <- function() {
  catalog <- pmn_builtin_catalog()
  catalog <- catalog[!duplicated(catalog$cyc_db), , drop = FALSE]
  labels <- paste0(catalog$cyc_db, " - ", catalog$species)
  stats::setNames(catalog$cyc_db, labels)
}

pmn_database_for_tax <- function(tax_id, organism_label = NULL) {
  catalog <- pmn_builtin_catalog()
  tax_id <- suppressWarnings(as.integer(tax_id))
  if (!is.na(tax_id)) {
    hit <- catalog[catalog$tax_id == tax_id, , drop = FALSE]
    if (nrow(hit) > 0) return(hit$cyc_db[1])
  }
  organism_label <- trimws(as.character(organism_label %||% ""))
  if (nzchar(organism_label)) {
    label_base <- sub("\\s*\\([^)]*\\)\\s*$", "", organism_label)
    hit <- catalog[tolower(catalog$species) == tolower(label_base), , drop = FALSE]
    if (nrow(hit) > 0) return(hit$cyc_db[1])
    label_low <- tolower(label_base)
    species_low <- tolower(catalog$species)
    partial_match <- grepl(label_low, species_low, fixed = TRUE) |
      vapply(species_low, function(sp) grepl(sp, label_low, fixed = TRUE), logical(1))
    hit <- catalog[partial_match, , drop = FALSE]
    if (nrow(hit) > 0) return(hit$cyc_db[1])
  }
  ""
}

normalize_pmn_gene_ids <- function(x) {
  x <- gene_join_key(x)
  x[!is.na(x) & nzchar(x)]
}

pmn_cyc_file_stem <- function(cyc_db) {
  cyc_db <- trimws(as.character(cyc_db %||% ""))
  stem <- tolower(gsub("[^A-Za-z0-9_]+", "", cyc_db))
  if (!grepl("cyc$", stem)) stem <- paste0(stem, "cyc")
  stem
}

pmn_pathway_file_url <- function(cyc_db) {
  paste0(PMN_PATHWAYS_BASE_URL, "/", pmn_cyc_file_stem(cyc_db), "_pathways.", PMN_PATHWAYS_DATE)
}

load_pmn_pathways_from_tsv <- function(cyc_db) {
  url <- pmn_pathway_file_url(cyc_db)
  tbl <- suppressWarnings(read_any_table(url, delim = "\t"))
  tbl <- as.data.frame(tbl, check.names = FALSE)
  pathway_col <- first_existing_col(tbl, c("Pathway-id", "pathway.id", "PathwayID", "pathway_code"))
  name_col <- first_existing_col(tbl, c("Pathway-name", "pathway.name", "PathwayName", "pathway_name"))
  gene_col <- first_existing_col(tbl, c("Gene-id", "gene_id", "GeneID", "Gene.ID", "Gene"))
  if (is.null(pathway_col) || is.null(name_col) || is.null(gene_col)) {
    stop("PMN pathway file for ", cyc_db, " is missing required columns Pathway-id, Pathway-name, and Gene-id.")
  }
  tbl <- tbl[!is.na(tbl[[pathway_col]]) & nzchar(tbl[[pathway_col]]) &
               !is.na(tbl[[gene_col]]) & nzchar(tbl[[gene_col]]), , drop = FALSE]
  if (nrow(tbl) == 0) stop("PMN pathway file for ", cyc_db, " contains no pathway-gene rows.")
  tbl$pmn_gene_id <- normalize_pmn_gene_ids(tbl[[gene_col]])
  tbl <- tbl[!is.na(tbl$pmn_gene_id) & nzchar(tbl$pmn_gene_id), , drop = FALSE]
  if (nrow(tbl) == 0) stop("No usable gene IDs were found in the PMN pathway file for ", cyc_db, ".")
  genes_by_pathway <- split(tbl$pmn_gene_id, tbl[[pathway_col]])
  genes_by_pathway <- lapply(genes_by_pathway, function(x) sort(unique(x[!is.na(x) & nzchar(x)])))
  genes_by_pathway <- genes_by_pathway[lengths(genes_by_pathway) > 0]
  pathway_names <- stats::aggregate(tbl[[name_col]], by = list(pathway_id = tbl[[pathway_col]]), FUN = function(x) {
    x <- x[!is.na(x) & nzchar(x)]
    if (length(x) == 0) "" else x[1]
  })
  pathway_names <- stats::setNames(as.character(pathway_names$x), as.character(pathway_names$pathway_id))
  list(
    genes_by_pathway = genes_by_pathway,
    pathway_names = pathway_names[names(genes_by_pathway)],
    source = url
  )
}

pmn_org_candidates <- function(cyc_db) {
  cyc_db <- trimws(as.character(cyc_db %||% ""))
  no_cyc <- sub("Cyc$", "", cyc_db, ignore.case = FALSE)
  unique(c(cyc_db, no_cyc, toupper(no_cyc), tolower(no_cyc), tolower(cyc_db)))
}

parse_biocyc_object_ids <- function(xml_text, classes = c("Gene", "Pathway")) {
  if (is.null(xml_text) || !nzchar(xml_text)) return(character())
  class_pattern <- paste(classes, collapse = "|")
  patterns <- c(
    paste0("<(?:", class_pattern, ")[^>]*(?:frameid|ID)=\"([^\"]+)\""),
    paste0("<(?:", class_pattern, ")[^>]*rdf:about=\"[^\"]*#([^\"]+)\"")
  )
  ids <- character()
  for (pat in patterns) {
    m <- gregexpr(pat, xml_text, perl = TRUE, ignore.case = TRUE)
    vals <- regmatches(xml_text, m)[[1]]
    if (length(vals) > 0 && !identical(vals, character(0))) {
      ids <- c(ids, sub(pat, "\\1", vals, perl = TRUE, ignore.case = TRUE))
    }
  }
  unique(ids[!is.na(ids) & nzchar(ids)])
}

parse_biocyc_pathway_names <- function(xml_text, pathway_ids) {
  out <- stats::setNames(pathway_ids, pathway_ids)
  for (pid in pathway_ids) {
    block_pat <- paste0("<[^>]*(?:frameid|ID)=\"", gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", pid), "\"[^>]*>.*?</[^>]+>")
    block_match <- regmatches(xml_text, regexpr(block_pat, xml_text, perl = TRUE, ignore.case = TRUE))
    block <- if (length(block_match) > 0) block_match[[1]] else NA_character_
    if (!is.na(block) && nzchar(block)) {
      name_match <- regmatches(block, regexpr("<common-name[^>]*>.*?</common-name>", block, perl = TRUE, ignore.case = TRUE))
      name <- if (length(name_match) > 0) name_match[[1]] else NA_character_
      if (!is.na(name) && nzchar(name)) {
        name <- gsub("<[^>]+>", "", name)
        name <- trimws(utils::URLdecode(name))
        name <- gsub("&amp;", "&", name, fixed = TRUE)
        if (nzchar(name)) out[pid] <- name
      }
    }
  }
  out
}

pmn_read_url <- function(url) {
  con <- url(url, open = "rt")
  on.exit(close(con), add = TRUE)
  paste(readLines(con, warn = FALSE), collapse = "\n")
}

load_pmn_pathways_from_webservice <- function(cyc_db) {
  hosts <- c("https://pmn.plantcyc.org", "https://plantcyc.org", "https://websvc.biocyc.org")
  last_error <- NULL
  for (host in hosts) {
    for (org in pmn_org_candidates(cyc_db)) {
      query <- paste0("[x:x<-", tolower(org), "^^pathways]")
      url_all <- paste0(host, "/xmlquery?query=", utils::URLencode(query, reserved = TRUE), "&detail=low")
      xml <- tryCatch(pmn_read_url(url_all), error = function(e) { last_error <<- e$message; NULL })
      pathway_ids <- parse_biocyc_object_ids(xml, classes = "Pathway")
      if (length(pathway_ids) == 0) next
      pathway_names <- parse_biocyc_pathway_names(xml, pathway_ids)
      genes_by_pathway <- list()
      for (pid in pathway_ids) {
        obj_id <- if (grepl(":", pid, fixed = TRUE)) pid else paste0(org, ":", pid)
        gene_url <- paste0(host, "/apixml?fn=genes-of-pathway&id=", utils::URLencode(obj_id, reserved = TRUE), "&detail=none")
        gene_xml <- tryCatch(pmn_read_url(gene_url), error = function(e) NULL)
        genes <- normalize_pmn_gene_ids(parse_biocyc_object_ids(gene_xml, classes = "Gene"))
        if (length(genes) > 0) genes_by_pathway[[pid]] <- genes
      }
      genes_by_pathway <- genes_by_pathway[lengths(genes_by_pathway) > 0]
      if (length(genes_by_pathway) > 0) {
        return(list(
          genes_by_pathway = genes_by_pathway,
          pathway_names = pathway_names[names(genes_by_pathway)],
          source = paste0(host, " / ", org)
        ))
      }
    }
  }
  stop("Could not load PMN/BioCyc pathway genes for ", cyc_db, ". Last error: ", last_error %||% "no pathway genes returned")
}

get_pmn_genes <- function(cyc_db = "AraCyc") {
  cyc_db <- trimws(as.character(cyc_db %||% ""))
  if (!nzchar(cyc_db)) stop("No PMN Cyc database selected.")
  tryCatch(
    load_pmn_pathways_from_tsv(cyc_db),
    error = function(e) {
      stop(
        "Could not load PMN pathway table for ", cyc_db, ". Expected file: ",
        pmn_pathway_file_url(cyc_db), ". Original error: ", e$message
      )
    }
  )
}

run_pmn_enrichment <- function(de_df, direction = c("up", "down", "all"), cyc_db = "AraCyc",
                               alpha = 0.05, lfc_cutoff = 1, min_set_size = 3,
                               p_adjust_method = "BH", p_col = "padj") {
  direction <- match.arg(direction)
  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  universe <- unique(normalize_pmn_gene_ids(de_df$gene_id))
  if (length(universe) < 5) stop("Too few background genes after PMN ID normalization.")

  if (direction == "up") interesting <- de_df$gene_id[de_df$DE_class == "up"]
  if (direction == "down") interesting <- de_df$gene_id[de_df$DE_class == "down"]
  if (direction == "all") interesting <- de_df$gene_id[de_df$DE_class %in% c("up", "down")]
  interesting <- intersect(unique(normalize_pmn_gene_ids(interesting)), universe)
  if (length(interesting) < 2) stop("Too few significant genes for PMN enrichment in this direction.")

  pmn_data <- get_pmn_genes(cyc_db = cyc_db)
  sets <- pmn_data$genes_by_pathway
  pathway_names <- pmn_data$pathway_names
  pmn_universe <- unique(unlist(sets, use.names = FALSE))
  overlap_n <- length(intersect(universe, pmn_universe))
  if (overlap_n == 0) {
    stop("No overlap between loaded gene IDs and ", cyc_db, " pathway genes. PMN usually expects the organism genome locus IDs used by that Cyc database.")
  }

  rows <- lapply(names(sets), function(pathway_id) {
    set_genes <- intersect(unique(sets[[pathway_id]]), universe)
    set_size <- length(set_genes)
    if (set_size < min_set_size) return(NULL)
    a <- length(intersect(set_genes, interesting))
    if (a == 0) return(NULL)
    b <- set_size - a
    c <- length(setdiff(interesting, set_genes))
    d <- max(length(universe) - a - b - c, 0)
    ft <- stats::fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE), alternative = "greater")
    pname <- unname(pathway_names[pathway_id])
    if (length(pname) == 0 || is.na(pname) || !nzchar(pname)) pname <- pathway_id
    data.frame(
      pathway.code = pathway_id,
      pathway.name = pname,
      PMN_DB = cyc_db,
      Direction = direction,
      Significant = a,
      Annotated = set_size,
      Significant_total = length(interesting),
      Background_total = length(universe),
      PMN_overlap_gene_ids = overlap_n,
      FoldEnrichment = (a / max(length(interesting), 1)) / (set_size / max(length(universe), 1)),
      p.value = ft$p.value,
      Genes = paste(sort(intersect(set_genes, interesting)), collapse = "; "),
      Data_source = pmn_data$source %||% "PMN/BioCyc web services",
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(out) || nrow(out) == 0) stop("No PMN pathways overlap the selected significant genes after size filtering.")
  out$p.adjusted <- stats::p.adjust(out$p.value, method = p_adjust_method)
  out <- out[order(out$p.adjusted, out$p.value), , drop = FALSE]
  rownames(out) <- NULL
  out
}

plot_pmn_bubble <- function(pmn_df, p_value_threshold = 0.05, top_n = 20, point_alpha = 0.82,
                            color_up = "#B2182B", color_down = "#2166AC", color_all = "#e6ac6a",
                            plot_theme = "classic", font_family = "serif") {
  if (is.null(pmn_df) || nrow(pmn_df) == 0) return(NULL)
  plot_df <- pmn_df[!is.na(pmn_df$p.adjusted) & pmn_df$p.adjusted <= p_value_threshold, , drop = FALSE]
  if (nrow(plot_df) == 0) return(NULL)
  plot_df <- head(plot_df[order(plot_df$p.adjusted, plot_df$p.value), , drop = FALSE], top_n)
  plot_df$pathway.short <- stringr::str_trunc(plot_df$pathway.name, 70)
  plot_df$neg_log10_padj <- -log10(pmax(plot_df$p.adjusted, .Machine$double.xmin))
  direction <- unique(tolower(plot_df$Direction))
  high_col <- color_up
  if (length(direction) == 1 && direction == "down") high_col <- color_down
  if (length(direction) == 1 && direction == "all") high_col <- color_all
  ggplot2::ggplot(plot_df, ggplot2::aes(x = FoldEnrichment, y = stats::reorder(pathway.short, FoldEnrichment))) +
    ggplot2::geom_point(ggplot2::aes(size = Significant, color = neg_log10_padj), alpha = point_alpha) +
    ggplot2::scale_color_gradient(low = "#979797", high = high_col) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(x = "Fold enrichment", y = NULL, size = "Genes", color = "-log10(FDR)", title = "PMN pathway enrichment")
}

read_gene_family_table_utf8 <- function(path) {
  read_raw_text <- function(path) {
    if (is_remote_path(path)) {
      con <- url(path, open = "rb")
      on.exit(close(con), add = TRUE)
      raw <- readBin(con, what = "raw", n = 50 * 1024 * 1024)
    } else {
      con <- file(path, open = "rb")
      on.exit(close(con), add = TRUE)
      raw <- readBin(con, what = "raw", n = file.info(path)$size)
    }
    rawToChar(raw)
  }

  tbl <- tryCatch(
    suppressWarnings(read_any_table(path, delim = "\t")),
    error = function(e) NULL
  )
  if (is.null(tbl)) {
    txt <- read_raw_text(path)
    txt <- iconv(txt, from = "latin1", to = "UTF-8", sub = "")
    tbl <- utils::read.table(text = txt, sep = "\t", header = TRUE, check.names = FALSE,
                             quote = "", comment.char = "", fill = TRUE)
  }
  tbl <- as.data.frame(tbl, check.names = FALSE)
  names(tbl) <- iconv(names(tbl), from = "", to = "UTF-8", sub = "")
  chr_cols <- vapply(tbl, is.character, logical(1))
  tbl[chr_cols] <- lapply(tbl[chr_cols], function(x) iconv(as.character(x), from = "", to = "UTF-8", sub = ""))
  tbl
}

load_at_gene_families <- function(path = DEFAULT_AT_GENE_FAMILIES_URL) {
  tbl <- read_gene_family_table_utf8(path)
  locus_col <- first_existing_col(tbl, c("Genomic_Locus_Tag", "gene_id", "GeneID", "Gene.ID", "Locus"))
  family_col <- first_existing_col(tbl, c("Gene_Family", "family", "GeneFamily"))
  subfamily_col <- first_existing_col(tbl, c("Sub_Family", "subfamily", "SubFamily"))
  if (is.null(locus_col) || is.null(family_col)) {
    stop("Gene family file must contain Genomic_Locus_Tag and Gene_Family columns.")
  }
  if (is.null(subfamily_col)) tbl$Sub_Family <- "" else names(tbl)[names(tbl) == subfamily_col] <- "Sub_Family"
  names(tbl)[names(tbl) == locus_col] <- "gene_id"
  names(tbl)[names(tbl) == family_col] <- "Gene_Family"
  tbl$gene_id <- toupper(trimws(as.character(tbl$gene_id)))
  tbl$Gene_Family <- trimws(as.character(tbl$Gene_Family))
  tbl$Sub_Family <- trimws(as.character(tbl$Sub_Family))
  tbl <- tbl[!is.na(tbl$gene_id) & nzchar(tbl$gene_id) &
               !is.na(tbl$Gene_Family) & nzchar(tbl$Gene_Family), , drop = FALSE]
  tbl <- tbl[!duplicated(tbl[, c("gene_id", "Gene_Family", "Sub_Family"), drop = FALSE]), , drop = FALSE]
  rownames(tbl) <- NULL
  tbl
}

setup_at_gene_family_analysis <- function(de_df, alpha = 0.05, lfc_cutoff = 1,
                                          family_file = DEFAULT_AT_GENE_FAMILIES_URL, p_col = "padj") {
  fam <- load_at_gene_families(family_file)
  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  de_df$family_gene_id <- toupper(trimws(as.character(de_df$gene_id)))
  de_df$gene_id <- de_df$family_gene_id
  fam$family_gene_id <- fam$gene_id
  merged <- merge(de_df, fam[, c("family_gene_id", "Gene_Family", "Sub_Family"), drop = FALSE],
                  by = "family_gene_id", all.x = FALSE, sort = FALSE)
  merged$family_gene_id <- NULL
  rownames(merged) <- NULL
  families <- sort(unique(fam$Gene_Family))
  list(
    families = fam,
    merged = merged,
    choices = families,
    alpha = alpha,
    lfc_cutoff = lfc_cutoff,
    source = family_file
  )
}

compute_at_gene_family <- function(family_name, ctx) {
  if (is.null(ctx) || is.null(ctx$merged)) stop("Gene family context has not been built.")
  family_name <- trimws(as.character(family_name %||% ""))
  family_name <- family_name[!is.na(family_name) & nzchar(family_name)]
  if (length(family_name) == 0) stop("No gene family selected.")
  out <- ctx$merged[ctx$merged$Gene_Family %in% family_name, , drop = FALSE]
  out <- out[order(out$padj, out$pValue, na.last = TRUE), , drop = FALSE]
  out <- out[!duplicated(out$gene_id), , drop = FALSE]
  rownames(out) <- NULL
  out
}

make_at_gene_family_volcano_plot <- function(family_df, family_name, alpha = 0.05, lfc_cutoff = 1,
                                             color_up = "#B2182B", color_down = "#2166AC", color_ns = "grey70",
                                             plot_theme = "classic", font_family = "serif", p_col = "padj") {
  if (is.null(family_df) || nrow(family_df) == 0) stop("No genes found for selected family.")
  make_gene_group_volcano_plot(
    family_df,
    family_name,
    alpha = alpha,
    lfc_cutoff = lfc_cutoff,
    p_col = p_col,
    color_up = color_up,
    color_down = color_down,
    color_ns = color_ns,
    plot_theme = plot_theme,
    font_family = font_family
  )
}

run_at_gene_family_enrichment <- function(de_df, direction = c("up", "down", "all"),
                                          alpha = 0.05, lfc_cutoff = 1,
                                          family_file = DEFAULT_AT_GENE_FAMILIES_URL,
                                          min_set_size = 3, p_adjust_method = "BH", p_col = "padj") {
  direction <- match.arg(direction)
  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  de_df$family_gene_id <- toupper(trimws(as.character(de_df$gene_id)))
  universe <- unique(de_df$family_gene_id[!is.na(de_df$family_gene_id) & nzchar(de_df$family_gene_id)])
  if (direction == "up") interesting <- de_df$family_gene_id[de_df$DE_class == "up"]
  if (direction == "down") interesting <- de_df$family_gene_id[de_df$DE_class == "down"]
  if (direction == "all") interesting <- de_df$family_gene_id[de_df$DE_class %in% c("up", "down")]
  interesting <- intersect(unique(interesting[!is.na(interesting) & nzchar(interesting)]), universe)
  if (length(interesting) < 2) stop("Too few significant genes for gene-family enrichment.")

  fam <- load_at_gene_families(family_file)
  sets <- split(fam$gene_id, fam$Gene_Family)
  rows <- lapply(names(sets), function(family_name) {
    set_genes <- intersect(unique(sets[[family_name]]), universe)
    set_size <- length(set_genes)
    if (set_size < min_set_size) return(NULL)
    a <- length(intersect(set_genes, interesting))
    if (a == 0) return(NULL)
    b <- set_size - a
    c <- length(setdiff(interesting, set_genes))
    d <- max(length(universe) - a - b - c, 0)
    ft <- stats::fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE), alternative = "greater")
    data.frame(
      Gene_Family = family_name,
      Direction = direction,
      Significant = a,
      Annotated = set_size,
      Significant_total = length(interesting),
      Background_total = length(universe),
      FoldEnrichment = (a / max(length(interesting), 1)) / (set_size / max(length(universe), 1)),
      p.value = ft$p.value,
      Genes = paste(sort(intersect(set_genes, interesting)), collapse = "; "),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(out) || nrow(out) == 0) stop("No gene families overlap the selected significant genes after size filtering.")
  out$p.adjusted <- stats::p.adjust(out$p.value, method = p_adjust_method)
  out <- out[order(out$p.adjusted, out$p.value), , drop = FALSE]
  rownames(out) <- NULL
  out
}

plot_at_gene_family_enrichment <- function(enrichment_df, p_value_threshold = 0.05, top_n = 10,
                                           point_alpha = 0.82, color_up = "#B2182B",
                                           color_down = "#2166AC", color_all = "#e6ac6a",
                                           plot_theme = "classic", font_family = "serif") {
  if (is.null(enrichment_df) || nrow(enrichment_df) == 0) return(NULL)
  if (!"p.adjusted" %in% names(enrichment_df)) {
    if (!"p.value" %in% names(enrichment_df)) return(NULL)
    enrichment_df$p.adjusted <- enrichment_df$p.value
  }
  plot_df <- enrichment_df[!is.na(enrichment_df$p.adjusted) & enrichment_df$p.adjusted <= p_value_threshold, , drop = FALSE]
  title <- "Gene family enrichment"
  if (nrow(plot_df) == 0) {
    plot_df <- enrichment_df[!is.na(enrichment_df$p.adjusted), , drop = FALSE]
    if (nrow(plot_df) == 0) return(NULL)
    title <- paste0("Top gene family enrichment (none pass FDR <= ", p_value_threshold, ")")
  }
  plot_df <- head(plot_df[order(plot_df$p.adjusted, plot_df$p.value), , drop = FALSE], top_n)
  plot_df$Family_short <- stringr::str_trunc(plot_df$Gene_Family, 70)
  plot_df$neg_log10_padj <- -log10(pmax(plot_df$p.adjusted, .Machine$double.xmin))
  direction <- unique(tolower(plot_df$Direction))
  high_col <- color_up
  if (length(direction) == 1 && direction == "down") high_col <- color_down
  if (length(direction) == 1 && direction == "all") high_col <- color_all
  ggplot2::ggplot(plot_df, ggplot2::aes(x = FoldEnrichment, y = stats::reorder(Family_short, FoldEnrichment))) +
    ggplot2::geom_point(ggplot2::aes(size = Significant, color = neg_log10_padj), alpha = point_alpha) +
    ggplot2::scale_color_gradient(low = "#979797", high = high_col) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::labs(x = "Fold enrichment", y = NULL, size = "Genes", color = "-log10(FDR)", title = title)
}

normalize_hgnc_id <- function(x) {
  x <- trimws(as.character(x))
  x <- sub("\\.0$", "", x)
  x <- ifelse(!is.na(x) & nzchar(x) & !grepl("^HGNC:", x, ignore.case = TRUE), paste0("HGNC:", x), x)
  toupper(x)
}

load_hgnc_gene_families <- function(family_url = DEFAULT_HGNC_FAMILY_URL,
                                    gene_has_family_url = DEFAULT_HGNC_GENE_HAS_FAMILY_URL) {
  fam <- as.data.frame(suppressWarnings(read_any_table(family_url, delim = ",")), check.names = FALSE)
  rel <- as.data.frame(suppressWarnings(read_any_table(gene_has_family_url, delim = ",")), check.names = FALSE)
  names(fam) <- trimws(names(fam))
  names(rel) <- trimws(names(rel))
  family_id_col <- first_existing_col(fam, c("family_id", "id", "Family ID", "family.id"))
  rel_family_id_col <- first_existing_col(rel, c("family_id", "Family ID", "family.id"))
  rel_hgnc_col <- first_existing_col(rel, c("hgnc_id", "HGNC ID", "hgnc.id", "gene_id"))
  if (!"name" %in% names(fam)) {
    stop("HGNC family.csv is missing the required family name column: name.")
  }
  if (is.null(family_id_col) || is.null(rel_family_id_col) || is.null(rel_hgnc_col)) {
    stop("HGNC family tables are missing required family_id/name or hgnc_id/family_id columns.")
  }
  fam_sub <- data.frame(
    family_id = trimws(as.character(fam[[family_id_col]])),
    Gene_Family = trimws(as.character(fam[["name"]])),
    stringsAsFactors = FALSE
  )
  rel_sub <- data.frame(
    hgnc_id = normalize_hgnc_id(rel[[rel_hgnc_col]]),
    family_id = trimws(as.character(rel[[rel_family_id_col]])),
    stringsAsFactors = FALSE
  )
  out <- merge(rel_sub, fam_sub, by = "family_id", all.x = TRUE, sort = FALSE)
  out <- out[!is.na(out$hgnc_id) & nzchar(out$hgnc_id) &
               !is.na(out$Gene_Family) & nzchar(out$Gene_Family), , drop = FALSE]
  out$Sub_Family <- ""
  out$gene_id <- out$hgnc_id
  out <- out[!duplicated(out[, c("hgnc_id", "family_id", "Gene_Family"), drop = FALSE]), , drop = FALSE]
  rownames(out) <- NULL
  out
}

map_gene_ids_to_hgnc_from_complete_set <- function(gene_ids, gene_id_type = "ENSEMBL",
                                                   complete_set_url = DEFAULT_HGNC_COMPLETE_SET_URL) {
  hgnc <- as.data.frame(suppressWarnings(read_any_table(complete_set_url, delim = "\t")), check.names = FALSE)
  names(hgnc) <- trimws(names(hgnc))
  keytype <- toupper(gene_id_type %||% "ENSEMBL")
  original <- as.character(gene_ids)
  lookup <- trimws(original)
  if (keytype == "ENSEMBL") lookup <- sub("\\.[0-9]+$", "", lookup)
  key_col <- switch(keytype,
    ENSEMBL = first_existing_col(hgnc, c("ensembl_gene_id", "ensembl_id", "ensembl")),
    SYMBOL = first_existing_col(hgnc, c("symbol", "approved_symbol")),
    ENTREZID = first_existing_col(hgnc, c("entrez_id", "entrezgene_id", "entrez")),
    REFSEQ = first_existing_col(hgnc, c("refseq_accession", "refseq_ids", "refseq_id", "refseq")),
    UNIPROT = first_existing_col(hgnc, c("uniprot_ids", "uniprot_id")),
    NULL
  )
  hgnc_col <- first_existing_col(hgnc, c("hgnc_id", "HGNC ID", "hgnc.id"))
  if (is.null(key_col) || is.null(hgnc_col)) {
    return(data.frame(gene_id = original, hgnc_id = NA_character_, stringsAsFactors = FALSE))
  }
  map <- data.frame(
    lookup_id = as.character(hgnc[[key_col]]),
    hgnc_id = normalize_hgnc_id(hgnc[[hgnc_col]]),
    stringsAsFactors = FALSE
  )
  map <- map[!is.na(map$lookup_id) & nzchar(map$lookup_id) &
               !is.na(map$hgnc_id) & nzchar(map$hgnc_id), , drop = FALSE]
  if (keytype %in% c("UNIPROT", "REFSEQ")) {
    map <- do.call(rbind, lapply(seq_len(nrow(map)), function(i) {
      ids <- trimws(unlist(strsplit(map$lookup_id[i], "\\||,|;")))
      ids <- ids[nzchar(ids)]
      data.frame(lookup_id = ids, hgnc_id = map$hgnc_id[i], stringsAsFactors = FALSE)
    }))
  }
  map$lookup_id <- trimws(as.character(map$lookup_id))
  if (keytype %in% c("ENSEMBL", "SYMBOL")) map$lookup_id <- toupper(map$lookup_id)
  lookup_key <- lookup
  if (keytype %in% c("ENSEMBL", "SYMBOL")) lookup_key <- toupper(lookup_key)
  map <- map[!duplicated(map$lookup_id), , drop = FALSE]
  out <- merge(data.frame(gene_id = original, lookup_id = lookup_key, stringsAsFactors = FALSE),
               map, by = "lookup_id", all.x = TRUE, sort = FALSE)
  out[, c("gene_id", "hgnc_id"), drop = FALSE]
}

map_gene_ids_to_hgnc <- function(gene_ids, gene_id_type = "ENSEMBL", orgdb = "org.Hs.eg.db") {
  original <- as.character(gene_ids)
  lookup <- trimws(original)
  keytype <- toupper(gene_id_type %||% "ENSEMBL")
  if (keytype == "ENSEMBL") lookup <- sub("\\.[0-9]+$", "", lookup)

  if (keytype %in% c("HGNC", "HGNC_ID")) {
    return(data.frame(gene_id = original, hgnc_id = normalize_hgnc_id(lookup), stringsAsFactors = FALSE))
  }

  hgnc_complete <- tryCatch(
    map_gene_ids_to_hgnc_from_complete_set(original, gene_id_type = keytype),
    error = function(e) NULL
  )
  if (!is.null(hgnc_complete) && any(!is.na(hgnc_complete$hgnc_id) & nzchar(hgnc_complete$hgnc_id))) {
    return(hgnc_complete)
  }

  out <- data.frame(gene_id = original, lookup_id = lookup, hgnc_id = NA_character_, stringsAsFactors = FALSE)
  if (requireNamespace("biomaRt", quietly = TRUE)) {
    mart_map <- tryCatch({
      mart <- biomaRt::useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
      filter <- switch(keytype,
        ENSEMBL = "ensembl_gene_id",
        SYMBOL = "hgnc_symbol",
        ENTREZID = "entrezgene_id",
        REFSEQ = NA_character_,
        UNIPROT = NA_character_,
        "ensembl_gene_id"
      )
      if (is.na(filter)) stop("biomaRt fallback is not configured for ", keytype)
      vals <- unique(out$lookup_id[!is.na(out$lookup_id) & nzchar(out$lookup_id)])
      bm <- biomaRt::getBM(attributes = c(filter, "hgnc_id"), filters = filter, values = vals, mart = mart)
      names(bm)[names(bm) == filter] <- "lookup_id"
      bm$lookup_id <- as.character(bm$lookup_id)
      bm$hgnc_id <- normalize_hgnc_id(bm$hgnc_id)
      bm <- bm[!is.na(bm$hgnc_id) & nzchar(bm$hgnc_id), c("lookup_id", "hgnc_id"), drop = FALSE]
      bm[!duplicated(bm$lookup_id), , drop = FALSE]
    }, error = function(e) NULL)
    if (!is.null(mart_map) && nrow(mart_map) > 0) {
      out <- merge(out, mart_map, by = "lookup_id", all.x = TRUE, sort = FALSE, suffixes = c("", ".bm"))
      out$hgnc_id <- out$hgnc_id.bm
      out$hgnc_id.bm <- NULL
    }
  }

  if (all(is.na(out$hgnc_id)) && requireNamespace("AnnotationDbi", quietly = TRUE) && requireNamespace(orgdb, quietly = TRUE)) {
    orgdb_obj <- getExportedValue(orgdb, orgdb)
    db_keytype <- keytype
    if (db_keytype == "HGNC_ID") db_keytype <- "HGNC"
    if (db_keytype %in% AnnotationDbi::keytypes(orgdb_obj) && "HGNC" %in% AnnotationDbi::columns(orgdb_obj)) {
      db_map <- tryCatch({
        AnnotationDbi::select(orgdb_obj, keys = unique(out$lookup_id), keytype = db_keytype, columns = "HGNC")
      }, error = function(e) NULL)
      if (!is.null(db_map) && nrow(db_map) > 0) {
        names(db_map)[names(db_map) == db_keytype] <- "lookup_id"
        names(db_map)[names(db_map) == "HGNC"] <- "hgnc_id"
        db_map$lookup_id <- as.character(db_map$lookup_id)
        db_map$hgnc_id <- normalize_hgnc_id(db_map$hgnc_id)
        db_map <- db_map[!is.na(db_map$hgnc_id) & nzchar(db_map$hgnc_id), c("lookup_id", "hgnc_id"), drop = FALSE]
        db_map <- db_map[!duplicated(db_map$lookup_id), , drop = FALSE]
        out <- merge(out[, c("gene_id", "lookup_id"), drop = FALSE], db_map, by = "lookup_id", all.x = TRUE, sort = FALSE)
      }
    }
  }
  out[, c("gene_id", "hgnc_id"), drop = FALSE]
}

setup_hgnc_gene_family_analysis <- function(de_df, alpha = 0.05, lfc_cutoff = 1,
                                            gene_id_type = "ENSEMBL", orgdb = "org.Hs.eg.db",
                                            family_url = DEFAULT_HGNC_FAMILY_URL,
                                            gene_has_family_url = DEFAULT_HGNC_GENE_HAS_FAMILY_URL, p_col = "padj") {
  hgnc_fam <- load_hgnc_gene_families(family_url, gene_has_family_url)
  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  de_df$original_gene_id <- as.character(de_df$gene_id)
  id_map <- map_gene_ids_to_hgnc(de_df$gene_id, gene_id_type = gene_id_type, orgdb = orgdb)
  de_df$join_row <- seq_len(nrow(de_df))
  mapped <- merge(de_df, id_map, by.x = "original_gene_id", by.y = "gene_id", all.x = TRUE, sort = FALSE)
  mapped <- mapped[order(mapped$join_row), , drop = FALSE]
  mapped$join_row <- NULL
  merged <- merge(mapped, hgnc_fam[, c("hgnc_id", "family_id", "Gene_Family", "Sub_Family"), drop = FALSE],
                  by = "hgnc_id", all.x = FALSE, sort = FALSE)
  if (nrow(merged) == 0) {
    mapped_n <- sum(!is.na(mapped$hgnc_id) & nzchar(mapped$hgnc_id))
    stop("No loaded genes could be matched to HGNC gene families. Mapped ",
         mapped_n, " input IDs to hgnc_id. Check that Gene ID type is correct for the current human DE table.")
  }
  merged$gene_id <- merged$original_gene_id
  rownames(merged) <- NULL
  list(
    families = hgnc_fam,
    merged = merged,
    choices = sort(unique(hgnc_fam$Gene_Family)),
    alpha = alpha,
    lfc_cutoff = lfc_cutoff,
    source = paste(family_url, gene_has_family_url, sep = " + "),
    backend = "human_hgnc"
  )
}

gene_family_backend_for_tax <- function(tax_id) {
  tax_id <- suppressWarnings(as.integer(tax_id))
  if (identical(tax_id, 3702L)) return("arabidopsis")
  if (identical(tax_id, 9606L)) return("human_hgnc")
  NA_character_
}

setup_gene_family_analysis <- function(de_df, tax_id = 3702, alpha = 0.05, lfc_cutoff = 1,
                                       gene_id_type = "TAIR", orgdb = "org.At.tair.db", p_col = "padj") {
  backend <- gene_family_backend_for_tax(tax_id)
  if (identical(backend, "arabidopsis")) {
    ctx <- setup_at_gene_family_analysis(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
    ctx$backend <- backend
    return(ctx)
  }
  if (identical(backend, "human_hgnc")) {
    return(setup_hgnc_gene_family_analysis(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff,
                                           gene_id_type = gene_id_type, orgdb = orgdb, p_col = p_col))
  }
  stop("Gene-family analysis is available only for Arabidopsis thaliana and Homo sapiens.")
}

run_annotation_column_group_enrichment <- function(de_df, group_col, separator = ";  ",
                                                   direction = c("up", "down", "all"),
                                                   alpha = 0.05, lfc_cutoff = 1, min_set_size = 3,
                                                   p_adjust_method = "BH", p_col = "padj") {
  direction <- match.arg(direction)
  de_df <- as.data.frame(de_df, check.names = FALSE)
  if (is.null(group_col) || !nzchar(group_col) || !group_col %in% names(de_df)) {
    stop("Select a valid annotation column for group enrichment.")
  }
  if (!"gene_id" %in% names(de_df)) stop("DE table is missing gene_id.")
  if (!all(c("log2FoldChange", "padj") %in% names(de_df))) {
    stop("DE table must include log2FoldChange and padj for group enrichment.")
  }

  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  de_df$.group_gene_id <- clean_gene_id(de_df$gene_id)
  group_text <- as.character(de_df[[group_col]])
  group_text[is.na(group_text)] <- ""
  annotated <- nzchar(trimws(group_text)) & !is.na(de_df$.group_gene_id) & nzchar(de_df$.group_gene_id)
  if (!any(annotated)) stop("No genes have values in the selected annotation column.")

  sep <- as.character(separator %||% ";  ")
  if (!nzchar(sep)) sep <- ";  "
  split_values <- strsplit(group_text[annotated], sep, fixed = TRUE)
  counts <- lengths(split_values)
  group_map <- data.frame(
    gene_id = rep(de_df$.group_gene_id[annotated], counts),
    Group = trimws(unlist(split_values, use.names = FALSE)),
    stringsAsFactors = FALSE
  )
  group_map <- group_map[!is.na(group_map$gene_id) & nzchar(group_map$gene_id) &
                           !is.na(group_map$Group) & nzchar(group_map$Group), , drop = FALSE]
  group_map <- group_map[!duplicated(group_map[, c("gene_id", "Group"), drop = FALSE]), , drop = FALSE]
  if (nrow(group_map) == 0) stop("No usable groups were found after splitting the selected annotation column.")

  universe <- unique(group_map$gene_id)
  if (direction == "up") interesting <- de_df$.group_gene_id[de_df$DE_class == "up"]
  if (direction == "down") interesting <- de_df$.group_gene_id[de_df$DE_class == "down"]
  if (direction == "all") interesting <- de_df$.group_gene_id[de_df$DE_class %in% c("up", "down")]
  interesting <- intersect(unique(interesting[!is.na(interesting) & nzchar(interesting)]), universe)
  if (length(interesting) < 2) stop("Too few significant genes with selected-column group annotations.")

  sets <- split(group_map$gene_id, group_map$Group)
  rows <- lapply(names(sets), function(group_name) {
    set_genes <- intersect(unique(sets[[group_name]]), universe)
    set_size <- length(set_genes)
    if (set_size < min_set_size) return(NULL)
    a <- length(intersect(set_genes, interesting))
    if (a == 0) return(NULL)
    b <- set_size - a
    c <- length(setdiff(interesting, set_genes))
    d <- max(length(universe) - a - b - c, 0)
    ft <- stats::fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE), alternative = "greater")
    data.frame(
      Gene_Family = group_name,
      Direction = direction,
      Significant = a,
      Annotated = set_size,
      Significant_total = length(interesting),
      Background_total = length(universe),
      FoldEnrichment = (a / max(length(interesting), 1)) / (set_size / max(length(universe), 1)),
      p.value = ft$p.value,
      Genes = paste(sort(intersect(set_genes, interesting)), collapse = "; "),
      Source_column = group_col,
      stringsAsFactors = FALSE
    )
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0) stop("No selected-column groups overlap the significant genes after size filtering.")
  out <- do.call(rbind, rows)
  out$p.adjusted <- stats::p.adjust(out$p.value, method = p_adjust_method)
  out <- out[order(out$p.adjusted, out$p.value), , drop = FALSE]
  rownames(out) <- NULL
  out
}
run_gene_family_enrichment <- function(de_df, tax_id = 3702, direction = c("up", "down", "all"),
                                       alpha = 0.05, lfc_cutoff = 1, min_set_size = 3,
                                       gene_id_type = "TAIR", orgdb = "org.At.tair.db",
                                       p_adjust_method = "BH", ctx = NULL, p_col = "padj") {
  backend <- gene_family_backend_for_tax(tax_id)
  if (identical(backend, "arabidopsis")) {
    if (!is.null(ctx) && identical(ctx$backend %||% "arabidopsis", "arabidopsis")) {
      de_df <- ctx$merged
      de_df$family_gene_id <- toupper(trimws(as.character(de_df$gene_id)))
      de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
      direction <- match.arg(direction)
      universe <- unique(de_df$family_gene_id[!is.na(de_df$family_gene_id) & nzchar(de_df$family_gene_id)])
      if (direction == "up") interesting <- de_df$family_gene_id[de_df$DE_class == "up"]
      if (direction == "down") interesting <- de_df$family_gene_id[de_df$DE_class == "down"]
      if (direction == "all") interesting <- de_df$family_gene_id[de_df$DE_class %in% c("up", "down")]
      interesting <- intersect(unique(interesting[!is.na(interesting) & nzchar(interesting)]), universe)
      fam <- ctx$families
      sets <- split(fam$gene_id, fam$Gene_Family)
    } else {
      return(run_at_gene_family_enrichment(de_df, direction = direction, alpha = alpha,
                                           lfc_cutoff = lfc_cutoff, min_set_size = min_set_size,
                                            p_adjust_method = p_adjust_method, p_col = p_col))
    }
    if (length(interesting) < 2) stop("Too few significant genes for gene-family enrichment.")
    rows <- lapply(names(sets), function(family_name) {
      set_genes <- intersect(unique(sets[[family_name]]), universe)
      set_size <- length(set_genes)
      if (set_size < min_set_size) return(NULL)
      a <- length(intersect(set_genes, interesting))
      if (a == 0) return(NULL)
      b <- set_size - a
      c <- length(setdiff(interesting, set_genes))
      d <- max(length(universe) - a - b - c, 0)
      ft <- stats::fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE), alternative = "greater")
      data.frame(Gene_Family = family_name, Direction = direction, Significant = a,
                 Annotated = set_size, Significant_total = length(interesting),
                 Background_total = length(universe),
                 FoldEnrichment = (a / max(length(interesting), 1)) / (set_size / max(length(universe), 1)),
                 p.value = ft$p.value,
                 Genes = paste(sort(intersect(set_genes, interesting)), collapse = "; "),
                 stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
    if (is.null(out) || nrow(out) == 0) stop("No gene families overlap the selected significant genes after size filtering.")
    out$p.adjusted <- stats::p.adjust(out$p.value, method = p_adjust_method)
    out <- out[order(out$p.adjusted, out$p.value), , drop = FALSE]
    rownames(out) <- NULL
    return(out)
  }
  if (identical(backend, "human_hgnc")) {
    if (is.null(ctx) || !identical(ctx$backend, "human_hgnc")) {
      ctx <- setup_hgnc_gene_family_analysis(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff,
                                              gene_id_type = gene_id_type, orgdb = orgdb, p_col = p_col)
    }
    universe <- unique(ctx$merged$hgnc_id[!is.na(ctx$merged$hgnc_id) & nzchar(ctx$merged$hgnc_id)])
    df <- classify_de(ctx$merged, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
    direction <- match.arg(direction)
    if (direction == "up") interesting <- df$hgnc_id[df$DE_class == "up"]
    if (direction == "down") interesting <- df$hgnc_id[df$DE_class == "down"]
    if (direction == "all") interesting <- df$hgnc_id[df$DE_class %in% c("up", "down")]
    interesting <- intersect(unique(interesting[!is.na(interesting) & nzchar(interesting)]), universe)
    if (length(interesting) < 2) stop("Too few significant genes with HGNC IDs for gene-family enrichment.")
    sets <- split(ctx$families$hgnc_id, ctx$families$Gene_Family)
    rows <- lapply(names(sets), function(family_name) {
      set_genes <- intersect(unique(sets[[family_name]]), universe)
      set_size <- length(set_genes)
      if (set_size < min_set_size) return(NULL)
      a <- length(intersect(set_genes, interesting))
      if (a == 0) return(NULL)
      b <- set_size - a
      c <- length(setdiff(interesting, set_genes))
      d <- max(length(universe) - a - b - c, 0)
      ft <- stats::fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE), alternative = "greater")
      data.frame(
        Gene_Family = family_name,
        Direction = direction,
        Significant = a,
        Annotated = set_size,
        Significant_total = length(interesting),
        Background_total = length(universe),
        FoldEnrichment = (a / max(length(interesting), 1)) / (set_size / max(length(universe), 1)),
        p.value = ft$p.value,
        Genes = paste(sort(unique(df$gene_id[df$hgnc_id %in% intersect(set_genes, interesting)])), collapse = "; "),
        stringsAsFactors = FALSE
      )
    })
    out <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
    if (is.null(out) || nrow(out) == 0) stop("No HGNC gene families overlap the selected significant genes after size filtering.")
    out$p.adjusted <- stats::p.adjust(out$p.value, method = p_adjust_method)
    out <- out[order(out$p.adjusted, out$p.value), , drop = FALSE]
    rownames(out) <- NULL
    return(out)
  }
  stop("Gene-family enrichment is available only for Arabidopsis thaliana and Homo sapiens.")
}

go_offspring_terms <- function(go_id) {
  unique(c(go_id, go_bp_descendants(go_id)[[1L]]))
}

go_bp_descendants <- function(go_ids) {
  if (!requireNamespace("GO.db", quietly = TRUE)) stop("Package GO.db is required.")
  if (!length(go_ids)) return(list())
  descendants <- AnnotationDbi::mget(go_ids, GO.db::GOBPOFFSPRING, ifnotfound = NA)
  lapply(descendants, function(ids) unique(as.character(ids[!is.na(ids)])))
}

go_term_title <- function(go_id) {
  if (!requireNamespace("GO.db", quietly = TRUE)) return(go_id)
  out <- tryCatch(GO.db::GOTERM[[go_id]]@Term, error = function(e) NA_character_)
  ifelse(is.na(out), go_id, out)
}

go_gene_index <- function(df, go_col = "GO_BP_terms") {
  if (!go_col %in% names(df)) return(list())
  txt <- as.character(df[[go_col]])
  txt[is.na(txt)] <- ""
  terms <- regmatches(txt, gregexpr("\\bGO:[0-9]{7}\\b", txt, ignore.case = TRUE, perl = TRUE))
  gene_ids <- as.character(df$gene_id)
  keep <- !is.na(gene_ids) & nzchar(gene_ids)
  terms <- terms[keep]
  by_term <- split(rep(gene_ids[keep], lengths(terms)), toupper(unlist(terms, use.names = FALSE)))
  lapply(by_term, unique)
}

go_genes_for_terms <- function(gene_index, terms) {
  unique(as.character(unlist(gene_index[terms], use.names = FALSE)))
}

go_offspring_enrichment_stats <- function(category_genes, universe_genes, significant_genes) {
  universe_genes <- unique(as.character(universe_genes))
  universe_genes <- universe_genes[!is.na(universe_genes) & nzchar(universe_genes)]
  category_genes <- intersect(unique(as.character(category_genes)), universe_genes)
  significant_genes <- intersect(unique(as.character(significant_genes)), universe_genes)

  background_total <- length(universe_genes)
  background_significant <- length(significant_genes)
  category_total <- length(category_genes)
  category_significant <- length(intersect(category_genes, significant_genes))
  expected <- if (background_total > 0) {
    category_total * background_significant / background_total
  } else {
    NA_real_
  }
  fold_enrichment <- if (is.finite(expected) && expected > 0) category_significant / expected else NA_real_

  testable <- background_total > 0 && category_total > 0 && category_total < background_total &&
    background_significant > 0 && background_significant < background_total
  fisher_result <- if (testable) {
    category_not_significant <- category_total - category_significant
    outside_significant <- background_significant - category_significant
    outside_not_significant <- background_total - category_total - outside_significant
    tryCatch(
      stats::fisher.test(
        matrix(
          c(category_significant, category_not_significant,
            outside_significant, outside_not_significant),
          nrow = 2,
          byrow = TRUE,
          dimnames = list(
            GO_membership = c("In_category", "Outside_category"),
            DE_status = c("Significant", "Not_significant")
          )
        ),
        alternative = "greater"
      ),
      error = function(e) NULL
    )
  } else {
    NULL
  }

  data.frame(
    Background_total = background_total,
    Background_significant = background_significant,
    Expected_significant = expected,
    Fold_enrichment = fold_enrichment,
    Odds_ratio = if (is.null(fisher_result)) NA_real_ else unname(fisher_result$estimate),
    P_value = if (is.null(fisher_result)) NA_real_ else fisher_result$p.value,
    stringsAsFactors = FALSE
  )
}

make_go_offspring_tables <- function(de_df, parent_go_ids, alpha = 0.05, lfc_cutoff = 1,
                                     orgdb = "org.At.tair.db", keytype = "TAIR", p_col = "padj",
                                     include_descendants = TRUE) {
  parent_go_ids <- parse_go_ids(parent_go_ids)
  if (!requireNamespace("GO.db", quietly = TRUE)) stop("Package GO.db is required.")
  invalid <- parent_go_ids[!go_term_ontology(parent_go_ids) %in% "BP"]
  if (length(invalid)) {
    stop("Enter valid GO Biological Process IDs. Unrecognized or non-BP IDs: ", paste(invalid, collapse = ", "))
  }
  descendants <- go_bp_descendants(parent_go_ids)
  de_df <- add_go_bp_column(de_df, orgdb = orgdb, keytype = keytype)
  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  gene_index <- go_gene_index(de_df)
  universe_genes <- go_genes_for_terms(gene_index, names(gene_index))
  if (!length(universe_genes)) stop("No tested genes have usable GO Biological Process annotations.")
  up_genes <- intersect(universe_genes, de_df$gene_id[de_df$DE_class == "up"])
  down_genes <- intersect(universe_genes, de_df$gene_id[de_df$DE_class == "down"])
  significant_genes <- union(up_genes, down_genes)

  rows <- lapply(parent_go_ids, function(go_id) {
    offspring_ids <- descendants[[go_id]]
    genes <- go_genes_for_terms(gene_index, c(go_id, offspring_ids))
    up_ids <- sort(intersect(genes, up_genes))
    down_ids <- sort(intersect(genes, down_genes))
    sig_ids <- sort(union(up_ids, down_ids))
    counts <- data.frame(
      Parent_GO_ID = go_id,
      Category = go_term_title(go_id),
      Offspring_terms = length(offspring_ids),
      Total = length(genes),
      Upregulated = length(up_ids),
      Downregulated = length(down_ids),
      Significant = length(sig_ids),
      Upregulated_gene_ids = paste(up_ids, collapse = "; "),
      Downregulated_gene_ids = paste(down_ids, collapse = "; "),
      Significant_gene_ids = paste(sig_ids, collapse = "; "),
      Percentage = if (length(genes)) paste0(round(100 * length(sig_ids) / length(genes), 2), "%") else "NA",
      stringsAsFactors = FALSE
    )
    cbind(
      counts,
      go_offspring_enrichment_stats(
        category_genes = genes,
        universe_genes = universe_genes,
        significant_genes = significant_genes
      )
    )
  })
  parents <- do.call(rbind, rows)
  parents$FDR <- stats::p.adjust(parents$P_value, method = "BH")
  rownames(parents) <- NULL
  offspring <- if (isTRUE(include_descendants)) {
    go_offspring_term_table(descendants, gene_index, universe_genes, up_genes, down_genes)
  } else {
    NULL
  }
  list(parents = parents, offspring = offspring)
}

go_offspring_term_table <- function(descendants, gene_index, universe_genes, up_genes, down_genes) {
  offspring_ids <- unique(unlist(descendants, use.names = FALSE))

  term_descendants <- go_bp_descendants(offspring_ids)
  counts <- vapply(seq_along(offspring_ids), function(i) {
    genes <- go_genes_for_terms(gene_index, c(offspring_ids[i], term_descendants[[i]]))
    is_up <- genes %in% up_genes
    is_down <- genes %in% down_genes
    c(length(genes), sum(is_up | is_down), sum(is_up), sum(is_down))
  }, integer(4L))
  total <- counts[1L, ]
  significant <- counts[2L, ]
  background_total <- length(universe_genes)
  background_significant <- length(union(up_genes, down_genes))
  expected <- total * background_significant / background_total
  testable <- total > 0 & total < background_total &
    background_significant > 0 & background_significant < background_total

  # The upper hypergeometric tail is the one-sided Fisher enrichment p-value.
  p_values <- rep(NA_real_, length(offspring_ids))
  p_values[testable] <- stats::phyper(
    significant[testable] - 1L, background_significant,
    background_total - background_significant, total[testable], lower.tail = FALSE
  )
  fdr <- rep(NA_real_, length(offspring_ids))
  fdr[testable] <- stats::p.adjust(p_values[testable], method = "BH")
  term_names <- character()
  if (length(offspring_ids)) {
    labels <- suppressMessages(AnnotationDbi::select(
      GO.db::GO.db, keys = offspring_ids, keytype = "GOID", columns = "TERM"
    ))
    term_names <- labels$TERM[match(offspring_ids, labels$GOID)]
  }
  terms <- data.frame(
    Offspring_GO_ID = offspring_ids,
    GO_term = term_names,
    Total = total,
    Significant = significant,
    Upregulated = counts[3L, ],
    Downregulated = counts[4L, ],
    Expected_significant = expected,
    Fold_enrichment = ifelse(expected > 0, significant / expected, NA_real_),
    P_value = p_values,
    FDR = fdr,
    stringsAsFactors = FALSE
  )

  # Expand to one row per parent-term pair after testing each term once.
  links <- data.frame(
    Parent_GO_ID = rep(names(descendants), lengths(descendants)),
    Offspring_GO_ID = unlist(descendants, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  matched <- terms[match(links$Offspring_GO_ID, terms$Offspring_GO_ID), , drop = FALSE]
  out <- cbind(links["Parent_GO_ID"], matched)
  out <- out[order(match(out$Parent_GO_ID, names(descendants)), out$FDR, out$P_value, out$Offspring_GO_ID), ]
  rownames(out) <- NULL
  out
}

make_go_offspring_summary <- function(de_df, parent_go_ids, alpha = 0.05, lfc_cutoff = 1,
                                      orgdb = "org.At.tair.db", keytype = "TAIR", p_col = "padj") {
  make_go_offspring_tables(
    de_df, parent_go_ids, alpha, lfc_cutoff, orgdb, keytype, p_col, include_descendants = FALSE
  )$parents
}

parse_pmn_pathway_codes <- function(pathway_codes) {
  pathway_codes <- trimws(unlist(strsplit(as.character(pathway_codes %||% ""), ",|;|\\s+")))
  pathway_codes <- unique(pathway_codes[!is.na(pathway_codes) & nzchar(pathway_codes)])
  if (length(pathway_codes) == 0) stop("Enter at least one PMN pathway code.")
  pathway_codes
}

make_pmn_pathway_summary <- function(de_df, pathway_codes, cyc_db = "AraCyc",
                                     alpha = 0.05, lfc_cutoff = 1, pmn_data = NULL, p_col = "padj") {
  pathway_codes <- parse_pmn_pathway_codes(pathway_codes)
  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  de_df$pmn_gene_id <- normalize_pmn_gene_ids(de_df$gene_id)
  de_df <- de_df[!is.na(de_df$pmn_gene_id) & nzchar(de_df$pmn_gene_id), , drop = FALSE]
  if (nrow(de_df) == 0) stop("No usable gene IDs were found in the loaded DE table for PMN matching.")

  if (is.null(pmn_data)) pmn_data <- get_pmn_genes(cyc_db = cyc_db)
  sets <- pmn_data$genes_by_pathway
  pathway_names <- pmn_data$pathway_names
  known_codes <- names(sets)
  rows <- lapply(pathway_codes, function(code) {
    hit <- known_codes[toupper(known_codes) == toupper(code)]
    if (length(hit) == 0) {
      return(data.frame(
        pathway.code = code,
        pathway.name = NA_character_,
        PMN_DB = cyc_db,
        Status = "Pathway code not found",
        Total_pathway_genes = 0,
        Matched_loaded_genes = 0,
        Upregulated = 0,
        Downregulated = 0,
        Significant = 0,
        Upregulated_gene_ids = "",
        Downregulated_gene_ids = "",
        Significant_gene_ids = "",
        stringsAsFactors = FALSE
      ))
    }
    pathway_id <- hit[1]
    pathway_genes <- unique(sets[[pathway_id]])
    sub <- de_df[de_df$pmn_gene_id %in% pathway_genes, , drop = FALSE]
    sig <- sub[sub$DE_class %in% c("up", "down"), , drop = FALSE]
    up_ids <- sort(unique(sig$gene_id[sig$DE_class == "up"]))
    down_ids <- sort(unique(sig$gene_id[sig$DE_class == "down"]))
    sig_ids <- sort(unique(sig$gene_id))
    matched_ids <- sort(unique(sub$gene_id))
    pname <- unname(pathway_names[pathway_id])
    if (length(pname) == 0 || is.na(pname) || !nzchar(pname)) pname <- pathway_id
    data.frame(
      pathway.code = pathway_id,
      pathway.name = pname,
      PMN_DB = cyc_db,
      Status = "Found",
      Total_pathway_genes = length(pathway_genes),
      Matched_loaded_genes = length(matched_ids),
      Upregulated = length(up_ids),
      Downregulated = length(down_ids),
      Significant = length(sig_ids),
      Upregulated_gene_ids = paste(up_ids, collapse = "; "),
      Downregulated_gene_ids = paste(down_ids, collapse = "; "),
      Significant_gene_ids = paste(sig_ids, collapse = "; "),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

make_pmn_pathway_gene_table <- function(de_df, pathway_codes, cyc_db = "AraCyc",
                                        alpha = 0.05, lfc_cutoff = 1, pmn_data = NULL, p_col = "padj") {
  pathway_codes <- parse_pmn_pathway_codes(pathway_codes)
  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  de_df$pmn_gene_id <- normalize_pmn_gene_ids(de_df$gene_id)
  de_df <- de_df[!is.na(de_df$pmn_gene_id) & nzchar(de_df$pmn_gene_id), , drop = FALSE]
  if (nrow(de_df) == 0) stop("No usable gene IDs were found in the loaded DE table for PMN matching.")

  if (is.null(pmn_data)) pmn_data <- get_pmn_genes(cyc_db = cyc_db)
  sets <- pmn_data$genes_by_pathway
  pathway_names <- pmn_data$pathway_names
  known_codes <- names(sets)

  rows <- lapply(pathway_codes, function(code) {
    hit <- known_codes[toupper(known_codes) == toupper(code)]
    if (length(hit) == 0) return(NULL)
    pathway_id <- hit[1]
    pathway_genes <- unique(sets[[pathway_id]])
    sub <- de_df[de_df$pmn_gene_id %in% pathway_genes, , drop = FALSE]
    if (nrow(sub) == 0) return(NULL)
    pname <- unname(pathway_names[pathway_id])
    if (length(pname) == 0 || is.na(pname) || !nzchar(pname)) pname <- pathway_id
    sub$pathway.code <- pathway_id
    sub$pathway.name <- pname
    sub$PMN_DB <- cyc_db
    sub$Total_pathway_genes <- length(pathway_genes)
    sub
  })
  out <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(out) || nrow(out) == 0) {
    return(data.frame())
  }
  out <- out[order(out$pathway.code, out$padj, out$pValue, na.last = TRUE), , drop = FALSE]
  out <- out[!duplicated(out[, intersect(c("pathway.code", "gene_id"), names(out)), drop = FALSE]), , drop = FALSE]
  rownames(out) <- NULL
  out
}

make_abiotic_stress_table <- function(de_df, dataset = c("all", "up", "down"), alpha = 0.05, lfc_cutoff = 1,
                                      orgdb = "org.At.tair.db", keytype = "TAIR", p_col = "padj") {
  dataset <- match.arg(dataset)
  de_df <- add_go_bp_column(de_df, orgdb = orgdb, keytype = keytype)
  de_df <- classify_de(de_df, alpha = alpha, lfc_cutoff = lfc_cutoff, p_col = p_col)
  gene_index <- go_gene_index(de_df)
  bg_total <- unique(de_df$gene_id)
  if (dataset == "all") bg_sig <- unique(de_df$gene_id[de_df$DE_class %in% c("up", "down")])
  if (dataset == "up") bg_sig <- unique(de_df$gene_id[de_df$DE_class == "up"])
  if (dataset == "down") bg_sig <- unique(de_df$gene_id[de_df$DE_class == "down"])

  stress_parents <- c(
    Cold = "GO:0009409",
    Osmotic = "GO:0006970",
    Salt = "GO:1902074",
    Water_deprivation = "GO:0009414",
    DNA_damage = "GO:0006974",
    Oxidative = "GO:0006979",
    UVB = "GO:0010224",
    Wounding = "GO:0009611",
    Heat = "GO:0009408"
  )
  stress_names <- c(
    Cold = "Cold stress", Osmotic = "Osmotic stress", Salt = "Salt stress",
    Water_deprivation = "Water deprivation", DNA_damage = "DNA damage",
    Oxidative = "Oxidative stress", UVB = "UV-B stress", Wounding = "Wounding", Heat = "Heat stress"
  )

  rows <- lapply(names(stress_parents), function(key) {
    terms <- go_offspring_terms(stress_parents[[key]])
    term_genes <- go_genes_for_terms(gene_index, terms)
    a <- length(intersect(term_genes, bg_sig))
    b <- length(setdiff(term_genes, bg_sig))
    c <- length(setdiff(bg_sig, term_genes))
    d <- max(length(bg_total) - a - b - c, 0)
    mat <- matrix(c(a, b, c, d), nrow = 2, byrow = TRUE,
                  dimnames = list(c("In_term", "Not_in_term"), c("Significant", "Not_significant")))
    ft <- tryCatch(stats::fisher.test(mat, alternative = "greater"), error = function(e) NULL)
    bg_rate <- length(bg_sig) / max(length(bg_total), 1)
    term_rate <- a / max(length(term_genes), 1)
    data.frame(
      Stress_type = key,
      Test_name = stress_names[[key]],
      Parent_GO_ID = stress_parents[[key]],
      Sig_in_term = a,
      Total_in_term = length(term_genes),
      Sig_in_background = length(bg_sig),
      Total_background = length(bg_total),
      Fold_enrichment = ifelse(bg_rate > 0, term_rate / bg_rate, NA_real_),
      P_value = if (is.null(ft)) NA_real_ else ft$p.value,
      Odds_ratio = if (is.null(ft)) NA_real_ else unname(ft$estimate),
      Significant = if (is.null(ft)) FALSE else ft$p.value < 0.05,
      Dataset = dataset,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out[order(out$P_value), , drop = FALSE]
}

make_abiotic_stress_plot <- function(stress_df, title = "Abiotic stress enrichment",
                                     plot_theme = "classic", font_family = "serif") {
  if (is.null(stress_df) || nrow(stress_df) == 0) stop("No stress enrichment table to plot.")
  stress_df$Label <- paste0("p=", signif(stress_df$P_value, 2), "\n", stress_df$Sig_in_term, "/", stress_df$Total_in_term)
  ggplot2::ggplot(stress_df, ggplot2::aes(x = stats::reorder(Test_name, Fold_enrichment), y = Fold_enrichment, fill = Significant)) +
    ggplot2::geom_col(alpha = 0.85) +
    ggplot2::geom_text(ggplot2::aes(label = Label), hjust = -0.05, size = 3) +
    ggplot2::coord_flip() +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey70")) +
    ggplot2::labs(x = NULL, y = "Fold enrichment", fill = "p < 0.05", title = title) +
    ggplot2::expand_limits(y = max(stress_df$Fold_enrichment, na.rm = TRUE) * 1.25)
}

plot_revigo_data <- function(plot_df, title = "REVIGO-like semantic reduction",
                             color_palette = "set1", show_labels = TRUE,
                             max_parent_labels = 8, parent_label_hjust = 0,
                             parent_label_nudge_x = 0.15, parent_label_segment_size = 0.3,
                             parent_label_colored = FALSE, parent_label_size = 3,
                             plot_theme = "classic", font_family = "serif") {
  if (is.null(plot_df) || nrow(plot_df) == 0) stop("No REVIGO-like plot data available.")
  parent_label_hjust <- suppressWarnings(as.numeric(parent_label_hjust %||% 0))
  if (!is.finite(parent_label_hjust) || is.na(parent_label_hjust)) parent_label_hjust <- 0
  parent_label_nudge_x <- suppressWarnings(as.numeric(parent_label_nudge_x %||% 0.15))
  if (!is.finite(parent_label_nudge_x) || is.na(parent_label_nudge_x)) parent_label_nudge_x <- 0.15
  parent_label_segment_size <- suppressWarnings(as.numeric(parent_label_segment_size %||% 0.3))
  if (!is.finite(parent_label_segment_size) || is.na(parent_label_segment_size)) parent_label_segment_size <- 0.3
  parent_label_size <- suppressWarnings(as.numeric(parent_label_size %||% 3))
  if (!is.finite(parent_label_size) || is.na(parent_label_size)) parent_label_size <- 3
  plot_df <- plot_df[!is.na(plot_df$plot_X) & !is.na(plot_df$plot_Y), , drop = FALSE]
  if (nrow(plot_df) == 0) stop("REVIGO-like reduction produced no plottable terms.")

  parent_terms <- unique(plot_df$parentTerm)
  cols <- pca_palette_values(length(parent_terms), color_palette)
  if (is.null(cols)) cols <- grDevices::rainbow(length(parent_terms))
  names(cols) <- parent_terms
  plot_df$hex_col <- cols[plot_df$parentTerm]

  label_df <- data.frame()
  if (isTRUE(show_labels)) {
    n_labels <- suppressWarnings(as.integer(max_parent_labels %||% 8))
    if (!is.finite(n_labels) || is.na(n_labels)) n_labels <- 8
    n_labels <- max(0, n_labels)
    parent_counts <- sort(table(plot_df$parentTerm), decreasing = TRUE)
    label_parents <- names(parent_counts)[seq_len(min(n_labels, length(parent_counts)))]
    label_df <- plot_df[plot_df$parentTerm %in% label_parents, , drop = FALSE]
    label_df <- label_df[!duplicated(label_df$parentTerm), , drop = FALSE]
  }

  x_range <- diff(range(plot_df$plot_X, na.rm = TRUE))
  y_range <- diff(range(plot_df$plot_Y, na.rm = TRUE))
  if (!is.finite(x_range) || x_range == 0) x_range <- 1
  if (!is.finite(y_range) || y_range == 0) y_range <- 1
  label_margin <- if (isTRUE(show_labels) && nrow(label_df) > 0) {
    max(nchar(label_df$parentTerm), na.rm = TRUE) * 0.15
  } else {
    0.1
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = plot_X, y = plot_Y, color = parentTerm)) +
    ggplot2::geom_point(ggplot2::aes(size = value), alpha = 0.5, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = cols, guide = "none") +
    ggplot2::geom_point(ggplot2::aes(size = value),
                        shape = 21, fill = "transparent", colour = ggplot2::alpha("black", 0.6),
                        show.legend = FALSE) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey50", linetype = "dashed") +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.75),
      axis.text.y = ggplot2::element_text(size = 9),
      axis.text.x = ggplot2::element_text(size = 9),
      axis.line = ggplot2::element_blank(),
      plot.margin = grid::unit(c(0.1, label_margin, 0.1, 0.1), "cm")
    ) +
    ggplot2::labs(y = "semantic space y", x = "semantic space x", title = title) +
    ggplot2::coord_cartesian(
      clip = "off",
      xlim = c(min(plot_df$plot_X, na.rm = TRUE) - x_range / 10, max(plot_df$plot_X, na.rm = TRUE) + x_range / 10),
      ylim = c(min(plot_df$plot_Y, na.rm = TRUE) - y_range / 10, max(plot_df$plot_Y, na.rm = TRUE) + y_range / 10)
    )
  if (isTRUE(show_labels) && nrow(label_df) > 0) {
    label_layer_args <- list(
      ggplot2::aes(label = parentTerm),
      data = label_df,
      direction = "y",
      hjust = parent_label_hjust,
      nudge_x = x_range * parent_label_nudge_x,
      fontface = "bold",
      family = font_family,
      size = parent_label_size,
      segment.size = parent_label_segment_size,
      segment.colour = "grey45",
      xlim = c(max(plot_df$plot_X, na.rm = TRUE) + x_range * parent_label_nudge_x, Inf),
      show.legend = FALSE
    )
    if (!isTRUE(parent_label_colored)) label_layer_args$colour <- "black"
    p <- p + do.call(ggrepel::geom_text_repel, label_layer_args)
  }
  list(plot = p, plot_data = plot_df, legend = data.frame(parentTerm = parent_terms, hex_col = unname(cols), stringsAsFactors = FALSE))
}

make_revigo_scatter_plot <- function(simMatrix, reducedTerms, title = "REVIGO-like semantic reduction",
                                     algorithm = "umap", color_palette = "set1",
                                     show_labels = TRUE, max_parent_labels = 8,
                                     parent_label_hjust = 0,
                                     parent_label_nudge_x = 0.15, parent_label_segment_size = 0.3,
                                     parent_label_colored = FALSE, parent_label_size = 3,
                                     plot_theme = "classic", font_family = "serif") {
  parent_label_hjust <- suppressWarnings(as.numeric(parent_label_hjust %||% 0))
  if (!is.finite(parent_label_hjust) || is.na(parent_label_hjust)) parent_label_hjust <- 0
  parent_label_nudge_x <- suppressWarnings(as.numeric(parent_label_nudge_x %||% 0.15))
  if (!is.finite(parent_label_nudge_x) || is.na(parent_label_nudge_x)) parent_label_nudge_x <- 0.15
  parent_label_segment_size <- suppressWarnings(as.numeric(parent_label_segment_size %||% 0.3))
  if (!is.finite(parent_label_segment_size) || is.na(parent_label_segment_size)) parent_label_segment_size <- 0.3
  parent_label_size <- suppressWarnings(as.numeric(parent_label_size %||% 3))
  if (!is.finite(parent_label_size) || is.na(parent_label_size)) parent_label_size <- 3
  algorithm <- match.arg(tolower(algorithm), c("umap", "pca"))
  scatter_data <- tryCatch({
    rrvgo::scatterPlot(simMatrix, reducedTerms, algorithm = algorithm)$data
  }, error = function(e) {
    if (algorithm == "umap") {
      rrvgo::scatterPlot(simMatrix, reducedTerms, algorithm = "pca")$data
    } else {
      stop(e)
    }
  })
  plot_df <- data.frame(
    term_ID = row.names(scatter_data),
    description = as.character(scatter_data$term),
    plot_X = as.numeric(scatter_data$V1),
    plot_Y = as.numeric(scatter_data$V2),
    value = as.numeric(scatter_data$score),
    parent = as.character(scatter_data$parent),
    parentTerm = as.character(scatter_data$parentTerm),
    stringsAsFactors = FALSE
  )
  plot_df <- plot_df[!is.na(plot_df$plot_X) & !is.na(plot_df$plot_Y), , drop = FALSE]
  if (nrow(plot_df) == 0) stop("REVIGO-like reduction produced no plottable terms.")

  parent_terms <- unique(plot_df$parentTerm)
  cols <- pca_palette_values(length(parent_terms), color_palette)
  if (is.null(cols)) cols <- grDevices::rainbow(length(parent_terms))
  names(cols) <- parent_terms
  plot_df$hex_col <- cols[plot_df$parentTerm]

  label_df <- data.frame()
  if (isTRUE(show_labels)) {
    n_labels <- suppressWarnings(as.integer(max_parent_labels %||% 8))
    if (!is.finite(n_labels) || is.na(n_labels)) n_labels <- 8
    n_labels <- max(0, n_labels)
    parent_counts <- sort(table(plot_df$parentTerm), decreasing = TRUE)
    label_parents <- names(parent_counts)[seq_len(min(n_labels, length(parent_counts)))]
    label_df <- plot_df[plot_df$parentTerm %in% label_parents, , drop = FALSE]
    label_df <- label_df[!duplicated(label_df$parentTerm), , drop = FALSE]
  }

  x_range <- diff(range(plot_df$plot_X, na.rm = TRUE))
  y_range <- diff(range(plot_df$plot_Y, na.rm = TRUE))
  if (!is.finite(x_range) || x_range == 0) x_range <- 1
  if (!is.finite(y_range) || y_range == 0) y_range <- 1
  label_margin <- if (isTRUE(show_labels) && nrow(label_df) > 0) {
    max(nchar(label_df$parentTerm), na.rm = TRUE) * 0.15
  } else {
    0.1
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = plot_X, y = plot_Y, color = parentTerm)) +
    ggplot2::geom_point(ggplot2::aes(size = value), alpha = 0.5, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = cols, guide = "none") +
    ggplot2::geom_point(ggplot2::aes(size = value),
                        shape = 21, fill = "transparent", colour = ggplot2::alpha("black", 0.6),
                        show.legend = FALSE) +
    plot_theme_choice(plot_theme, base_size = 12, font_family = font_family) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey50", linetype = "dashed") +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.75),
      axis.text.y = ggplot2::element_text(size = 9),
      axis.text.x = ggplot2::element_text(size = 9),
      axis.line = ggplot2::element_blank(),
      plot.margin = grid::unit(c(0.1, label_margin, 0.1, 0.1), "cm")
    ) +
    ggplot2::labs(y = "semantic space y", x = "semantic space x", title = title) +
    ggplot2::coord_cartesian(
      clip = "off",
      xlim = c(min(plot_df$plot_X, na.rm = TRUE) - x_range / 10, max(plot_df$plot_X, na.rm = TRUE) + x_range / 10),
      ylim = c(min(plot_df$plot_Y, na.rm = TRUE) - y_range / 10, max(plot_df$plot_Y, na.rm = TRUE) + y_range / 10)
    )
  if (isTRUE(show_labels) && nrow(label_df) > 0) {
    label_layer_args <- list(
      ggplot2::aes(label = parentTerm),
      data = label_df,
      direction = "y",
      hjust = parent_label_hjust,
      nudge_x = x_range * parent_label_nudge_x,
      fontface = "bold",
      family = font_family,
      size = parent_label_size,
      segment.size = parent_label_segment_size,
      segment.colour = "grey45",
      xlim = c(max(plot_df$plot_X, na.rm = TRUE) + x_range * parent_label_nudge_x, Inf),
      show.legend = FALSE
    )
    if (!isTRUE(parent_label_colored)) label_layer_args$colour <- "black"
    p <- p + do.call(ggrepel::geom_text_repel, label_layer_args)
  }
  list(plot = p, plot_data = plot_df, legend = data.frame(parentTerm = parent_terms, hex_col = unname(cols), stringsAsFactors = FALSE))
}

run_rrvgo_reduce <- function(go_df, ontology = "BP", top_n = 80, threshold = 0.7, title = "REVIGO-like semantic reduction",
                             orgdb = "org.At.tair.db", plot_theme = "classic", font_family = "serif",
                             algorithm = "umap", color_palette = "set1", show_labels = TRUE,
                             max_parent_labels = 8, parent_label_hjust = 0,
                             parent_label_nudge_x = 0.15, parent_label_segment_size = 0.3,
                             parent_label_colored = FALSE, parent_label_size = 3) {
  required <- c("rrvgo", orgdb, "ggplot2", "ggrepel")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "))
  if (is.null(go_df) || nrow(go_df) < 2) stop("At least two GO terms are required for semantic reduction.")
  go_df <- go_df[order(go_df$pValue_num), , drop = FALSE]
  go_df <- head(go_df, top_n)
  scores <- stats::setNames(-log10(pmax(go_df$pValue_num, .Machine$double.xmin)), go_df$GO.ID)
  simMatrix <- rrvgo::calculateSimMatrix(names(scores), orgdb = orgdb, ont = ontology, method = "Rel")
  reducedTerms <- rrvgo::reduceSimMatrix(simMatrix, scores, threshold = threshold, orgdb = orgdb)
  scatter <- make_revigo_scatter_plot(
    simMatrix, reducedTerms,
    title = title,
    algorithm = algorithm,
    color_palette = color_palette,
    show_labels = show_labels,
    max_parent_labels = max_parent_labels,
    parent_label_hjust = parent_label_hjust,
    parent_label_nudge_x = parent_label_nudge_x,
    parent_label_segment_size = parent_label_segment_size,
    parent_label_colored = parent_label_colored,
    parent_label_size = parent_label_size,
    plot_theme = plot_theme,
    font_family = font_family
  )
  list(plot = scatter$plot, table = as.data.frame(reducedTerms), plot_data = scatter$plot_data, legend = scatter$legend)
}

make_revigo_treemap_plot <- function(reduced_terms, title = "REVIGO-like treemap") {
  if (is.null(reduced_terms) || nrow(reduced_terms) == 0) stop("No REVIGO-like reduced terms available.")
  rrvgo::treemapPlot(reduced_terms, size = "score", title = title)
}

save_plot_png <- function(plot_obj, file, width = 9, height = 6, dpi = 300) {
  ggplot2::ggsave(filename = file, plot = plot_obj, width = width, height = height, dpi = dpi, bg = "white")
}

render_svg_plot <- function(plot_obj, w, h) {
  if (is.null(plot_obj)) return(NULL)
  tf <- tempfile(fileext = ".svg")
  on.exit(unlink(tf), add = TRUE)
  tryCatch({
    ggplot2::ggsave(tf, plot = plot_obj, width = max(w, 100)/100, height = max(h, 100)/100, device = "svg", bg = "white")
    svg_code <- paste(readLines(tf, warn = FALSE), collapse = "\n")
    shiny::HTML(svg_code)
  }, error = function(e) {
    shiny::tags$div(style = "color: red; padding: 20px;", paste("Error rendering SVG:", e$message))
  })
}

download_plot_ui <- function(id, default_btn_label = "Download") {
  shiny::div(class = "download-row", style = "display: flex; align-items: center; gap: 10px; margin-top: 6px;",
    shiny::selectInput(paste0("format_", id), NULL, choices = c("SVG" = "svg", "PNG" = "png", "PDF" = "pdf"), width = "80px", selectize = FALSE),
    shiny::downloadButton(paste0("download_", id), default_btn_label)
  )
}

download_plot_server <- function(plot_reactive, format_reactive, filename_prefix, w_input, h_input) {
  shiny::downloadHandler(
    filename = function() {
      prefix <- if (is.function(filename_prefix)) filename_prefix() else filename_prefix
      paste0(prefix, "_", Sys.Date(), ".", format_reactive())
    },
    content = function(file) {
      shiny::req(plot_reactive())
      w_in <- max(w_input(), 100) / 96
      h_in <- max(h_input(), 100) / 96
      fmt  <- format_reactive()
      if (fmt == "png") {
        ggplot2::ggsave(file, plot = plot_reactive(),
                        width = w_in, height = h_in, units = "in", dpi = 96, bg = "white")
      } else if (fmt == "svg") {
        if (requireNamespace("svglite", quietly = TRUE)) {
          svglite::svglite(file = file, width = w_in, height = h_in, bg = "white")
        } else {
          grDevices::svg(filename = file, width = w_in, height = h_in, bg = "white")
        }
        print(plot_reactive())
        grDevices::dev.off()
      } else if (fmt == "pdf") {
        grDevices::pdf(file = file, width = w_in, height = h_in, bg = "white")
        print(plot_reactive())
        grDevices::dev.off()
      }
    }
  )
}
