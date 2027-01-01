# Shared helpers for the airway dexamethasone DESeq2 analysis.

project_root <- function() {
  # Prefer the repository root whether the script is launched from / or notebooks/.
  candidates <- c(
    getwd(),
    normalizePath(file.path(getwd(), ".."), mustWork = FALSE),
    "/kaggle/working"
  )
  for (path in candidates) {
    if (file.exists(file.path(path, "R", "helpers.R")) ||
        file.exists(file.path(path, "DESCRIPTION"))) {
      return(normalizePath(path, mustWork = FALSE))
    }
  }
  getwd()
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)
  invisible(path)
}

save_png <- function(plot, filename, width = 8, height = 6, dpi = 300) {
  ggplot2::ggsave(
    filename = filename,
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
  invisible(filename)
}

theme_lab <- function(base_size = 12) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.subtitle = ggplot2::element_text(colour = "grey30"),
      legend.position = "right",
      strip.background = ggplot2::element_rect(fill = "grey95", colour = NA)
    )
}

dex_colours <- c(untrt = "#4C78A8", trt = "#E45756")
cell_colours <- c(
  N61311 = "#4C78A8",
  N052611 = "#F58518",
  N080611 = "#54A24B",
  N061011 = "#B279A2"
)

strip_ensembl_version <- function(ids) {
  sub("\\.\\d+$", "", ids)
}

map_ensembl_annotation <- function(ensembl_ids) {
  ids <- strip_ensembl_version(ensembl_ids)
  symbols <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = ids,
    column = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  entrez <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = ids,
    column = "ENTREZID",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  data.frame(
    ensembl = ensembl_ids,
    ensembl_stripped = ids,
    symbol = unname(symbols),
    entrez = unname(entrez),
    stringsAsFactors = FALSE
  )
}

load_airway_counts <- function(data_dir = NULL) {
  # Primary source: Bioconductor experiment package (Himes et al. 2014; GSE52778).
  if (requireNamespace("airway", quietly = TRUE)) {
    env <- new.env(parent = emptyenv())
    utils::data("airway", package = "airway", envir = env)
    se <- env$airway
    return(list(se = se, source = "Bioconductor package airway (GSE52778)"))
  }

  # Optional Kaggle attachment (same GEO experiment, scaled counts).
  kaggle_counts <- "/kaggle/input/indian-women-in-defense/airway_scaledcounts.csv"
  kaggle_meta <- "/kaggle/input/indian-women-in-defense/airway_metadata.csv"
  if (file.exists(kaggle_counts) && file.exists(kaggle_meta)) {
    counts <- as.matrix(utils::read.csv(kaggle_counts, row.names = 1, check.names = FALSE))
    meta <- utils::read.csv(kaggle_meta, stringsAsFactors = FALSE)
    se <- scaled_counts_to_se(counts, meta)
    return(list(se = se, source = "Kaggle dataset usharengaraju/indian-women-in-defense"))
  }

  # Local copy committed for offline reproduction, if present.
  if (!is.null(data_dir)) {
    local_rds <- file.path(data_dir, "airway_se.rds")
    if (file.exists(local_rds)) {
      se <- readRDS(local_rds)
      return(list(se = se, source = paste("local file", local_rds)))
    }
  }

  stop("Could not load the airway dataset from Bioconductor, Kaggle input, or data/.")
}

scaled_counts_to_se <- function(counts, meta) {
  # Fallback constructor used only if the Bioconductor object is unavailable.
  stopifnot(ncol(counts) == nrow(meta))
  if (!all(colnames(counts) %in% meta$id) && "id" %in% names(meta)) {
    counts <- counts[, meta$id, drop = FALSE]
  }
  rownames(meta) <- if ("id" %in% names(meta)) meta$id else rownames(meta)
  meta$dex <- ifelse(meta$dex %in% c("trt", "treated", "dex"), "trt", "untrt")
  meta$cell <- if ("cell" %in% names(meta)) meta$cell else meta$celltype
  meta$dex <- factor(meta$dex, levels = c("untrt", "trt"))
  meta$cell <- factor(meta$cell)
  SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = round(counts)),
    colData = meta
  )
}

prepare_coldata <- function(se) {
  cd <- as.data.frame(SummarizedExperiment::colData(se))
  if (!"dex" %in% names(cd) && "dex" %in% colnames(SummarizedExperiment::colData(se))) {
    cd$dex <- SummarizedExperiment::colData(se)$dex
  }
  cd$dex <- factor(as.character(cd$dex), levels = c("untrt", "trt"))
  cd$cell <- factor(as.character(cd$cell))
  cd$sample <- rownames(cd)
  cd
}

qc_table <- function(counts, coldata) {
  lib <- colSums(counts)
  detected <- colSums(counts > 0)
  data.frame(
    sample = colnames(counts),
    cell = as.character(coldata[colnames(counts), "cell"]),
    dex = as.character(coldata[colnames(counts), "dex"]),
    library_size = as.numeric(lib),
    genes_detected = as.integer(detected),
    stringsAsFactors = FALSE
  )
}

filter_low_counts <- function(counts, min_count = 10, min_samples = 4) {
  keep <- rowSums(counts >= min_count) >= min_samples
  keep
}

wald_ci <- function(lfc, lfcse, level = 0.95) {
  z <- stats::qnorm(1 - (1 - level) / 2)
  data.frame(
    lfc_ci_low = lfc - z * lfcse,
    lfc_ci_high = lfc + z * lfcse
  )
}

format_p <- function(p) {
  ifelse(is.na(p), NA_character_, format(p, digits = 3, scientific = TRUE))
}

read_gmt <- function(path) {
  lines <- readLines(path, warn = FALSE)
  sets <- lapply(strsplit(lines, "\t"), function(x) unique(x[-(1:2)]))
  names(sets) <- vapply(strsplit(lines, "\t"), `[`, character(1), 1)
  sets
}

load_hallmark_pathways <- function(cache_dir = "data") {
  # Download the public Broad GMT first. msigdbr is a fallback if Broad is unreachable.
  ensure_dir(cache_dir)
  gmt_path <- file.path(cache_dir, "h.all.entrez.gmt")
  urls <- c(
    "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/h.all.v2025.1.Hs.entrez.gmt",
    "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/h.all.v2024.1.Hs.entrez.gmt"
  )
  if (!file.exists(gmt_path) || file.info(gmt_path)$size < 1000) {
    for (url in urls) {
      status <- tryCatch(
        {
          utils::download.file(url, destfile = gmt_path, mode = "wb", quiet = TRUE)
          TRUE
        },
        error = function(e) FALSE
      )
      if (isTRUE(status) && file.exists(gmt_path) && file.info(gmt_path)$size > 1000) {
        break
      }
    }
  }
  if (file.exists(gmt_path) && file.info(gmt_path)$size > 1000) {
    return(list(pathways = read_gmt(gmt_path), source = paste("Broad MSigDB Hallmark GMT:", gmt_path)))
  }

  if (requireNamespace("msigdbr", quietly = TRUE)) {
    hallmark <- tryCatch(
      msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
      error = function(e) NULL
    )
    if (!is.null(hallmark) && nrow(hallmark) > 0) {
      gene_col <- if ("ncbi_gene" %in% names(hallmark)) "ncbi_gene" else "entrez_gene"
      pathways <- split(as.character(hallmark[[gene_col]]), hallmark$gs_name)
      pathways <- lapply(pathways, function(x) unique(x[!is.na(x) & x != ""]))
      return(list(pathways = pathways, source = "msigdbr Hallmark collection"))
    }
  }

  stop("Could not load MSigDB Hallmark gene sets from Broad Institute or msigdbr.")
}
