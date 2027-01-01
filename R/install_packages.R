# Install packages required for the airway DESeq2 analysis.
# Safe to run on a laptop or on Kaggle (needs internet).

cran_repo <- "https://cloud.r-project.org"

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = cran_repo)
}

cran_pkgs <- c(
  "ggplot2", "dplyr", "tidyr", "tibble", "stringr", "readr",
  "pheatmap", "RColorBrewer", "ggrepel", "matrixStats", "scales",
  "ashr", "jsonlite"
)

bioc_pkgs <- c(
  "DESeq2", "airway", "apeglm", "AnnotationDbi", "org.Hs.eg.db",
  "clusterProfiler", "enrichplot", "fgsea", "SummarizedExperiment"
)

need_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(need_cran) > 0) {
  install.packages(need_cran, repos = cran_repo)
}

need_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(need_bioc) > 0) {
  BiocManager::install(need_bioc, update = FALSE, ask = FALSE)
}

missing <- c(cran_pkgs, bioc_pkgs)[
  !vapply(c(cran_pkgs, bioc_pkgs), requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing) > 0) {
  stop("Failed to install: ", paste(missing, collapse = ", "))
}

message("All analysis packages are available.")
