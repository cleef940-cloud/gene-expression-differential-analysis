#!/usr/bin/env python3
"""Build a self-contained R notebook from the analysis sources."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HELPERS = (ROOT / "R" / "helpers.R").read_text()
ANALYSIS = (ROOT / "R" / "run_analysis.R").read_text()

# Drop the script shebang / setwd block; the notebook sets its own working directory.
analysis_body = ANALYSIS.split('source(file.path("R", "helpers.R"))', 1)[1]


def md(source: str) -> dict:
    return {
        "cell_type": "markdown",
        "metadata": {},
        "source": [line + "\n" for line in source.strip("\n").split("\n")],
    }


def code(source: str) -> dict:
    lines = source.strip("\n").split("\n")
    return {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": [line + "\n" for line in lines[:-1]] + ([lines[-1] + "\n"] if lines else []),
    }


cells = [
    md(
        """
# Dexamethasone response in airway smooth muscle: a paired DESeq2 analysis

**Audience.** Translational and computational scientists reviewing an RNA-seq study of glucocorticoid treatment.

**Question.** After 18 hours of 1 µM dexamethasone, which genes and pathways change in human airway smooth muscle cells, and how confident can we be in those calls?

**Design.** Four primary cell lines, each with an untreated and a treated library (Himes et al., *PLoS ONE* 2014; GEO [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)). The paired layout is the reason the model is `~ cell + dex`.

This notebook is self-contained. It installs missing Bioconductor packages, loads the public count matrix, and writes figures and tables. On Kaggle, turn **Internet** on. The optional Kaggle dataset [RNA-seq Airway Data](https://www.kaggle.com/datasets/usharengaraju/indian-women-in-defense) can be attached as a fallback; the notebook does not require it.
"""
    ),
    md(
        """
## 1. Install packages

Kaggle R images already contain many Bioconductor packages. The chunk below installs only what is missing. `BiocManager` is installed from CRAN first, as required for a clean Kaggle run.
"""
    ),
    code(
        r'''
# Install any missing packages. Safe to re-run.
cran_repo <- "https://cloud.r-project.org"
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = cran_repo)
}

cran_pkgs <- c(
  "ggplot2", "dplyr", "tidyr", "tibble", "pheatmap", "RColorBrewer",
  "ggrepel", "matrixStats", "scales"
)
bioc_pkgs <- c(
  "DESeq2", "airway", "apeglm", "AnnotationDbi", "org.Hs.eg.db",
  "clusterProfiler", "enrichplot", "fgsea", "SummarizedExperiment"
)

need_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(need_cran) > 0) install.packages(need_cran, repos = cran_repo)

need_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(need_bioc) > 0) BiocManager::install(need_bioc, update = FALSE, ask = FALSE)

missing <- c(cran_pkgs, bioc_pkgs)[!vapply(c(cran_pkgs, bioc_pkgs), requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) stop("Missing packages: ", paste(missing, collapse = ", "))
cat("All required packages are available.\n")
'''
    ),
    md(
        """
## 2. Setup and helper functions

The analysis writes figures to `figures/` and tables to `results/`. Helper functions keep the modelling code readable and make the Kaggle notebook independent of local files.
"""
    ),
    code(
        """
# Working directory: Kaggle uses /kaggle/working; locally, run from the repo root
# or from notebooks/.
if (dir.exists("/kaggle/working")) {
  setwd("/kaggle/working")
} else if (basename(getwd()) == "notebooks") {
  setwd("..")
}

"""
        + HELPERS
        + """

suppressPackageStartupMessages({
  library(DESeq2)
  library(SummarizedExperiment)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(pheatmap)
  library(RColorBrewer)
  library(ggrepel)
  library(matrixStats)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(enrichplot)
  library(fgsea)
})

set.seed(20270101)
fig_dir <- ensure_dir("figures")
res_dir <- ensure_dir("results")
data_dir <- ensure_dir("data")
options(repr.plot.width = 9, repr.plot.height = 6)
cat("Working directory:", getwd(), "\\n")
"""
    ),
    md(
        """
## 3. Load the public count matrix

The Bioconductor `airway` package redistributes gene-level counts from Himes et al. Each row is an Ensembl gene; each column is one library. Metadata include cell line and dexamethasone status.

**Assumptions at this stage**
- Counts are non-negative integers (or integer-like) suitable for a negative-binomial model.
- The eight libraries are the intended analysis set: four donors × two treatments.
- Cell line is a blocking factor, not a nuisance to ignore.
"""
    ),
    code(
        """
loaded <- load_airway_counts(data_dir = data_dir)
se <- loaded$se
coldata <- prepare_coldata(se)
SummarizedExperiment::colData(se)$dex <- coldata$dex
SummarizedExperiment::colData(se)$cell <- coldata$cell

counts_raw <- as.matrix(SummarizedExperiment::assay(se, "counts"))
storage.mode(counts_raw) <- "integer"
saveRDS(se, file.path(data_dir, "airway_se.rds"), compress = "xz")

cat("Data source:", loaded$source, "\\n")
cat("Genes x samples:", nrow(counts_raw), "x", ncol(counts_raw), "\\n")
print(coldata[, c("sample", "cell", "dex")])
"""
    ),
    md(
        """
## 4. Quality control

Library size is the total number of assigned counts. Large differences in depth do not by themselves invalidate the study, but they must be normalised. We also count how many genes are detected in each library. A sample with a collapsed library or far fewer detected genes would be a candidate outlier.
"""
    ),
    code(
        """
qc <- qc_table(counts_raw, coldata)
write.csv(qc, file.path(res_dir, "qc_library_sizes.csv"), row.names = FALSE)
print(qc)

qc_plot_df <- qc %>%
  mutate(dex = factor(dex, levels = c("untrt", "trt")))

p_lib <- ggplot(qc_plot_df, aes(x = reorder(sample, library_size), y = library_size / 1e6, fill = dex)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = dex_colours, labels = c(untrt = "Untreated", trt = "Dexamethasone")) +
  labs(
    title = "Library sizes vary about two-fold across the eight RNA-seq samples",
    subtitle = "Himes et al. 2014 airway smooth muscle; GSE52778. Size-factor normalisation accounts for depth.",
    x = NULL, y = "Mapped reads (millions)", fill = "Treatment"
  ) +
  theme_lab() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
print(p_lib)
save_png(p_lib, file.path(fig_dir, "fig01_library_sizes.png"), width = 8.5, height = 5.5)

p_det <- ggplot(qc_plot_df, aes(x = reorder(sample, genes_detected), y = genes_detected, fill = dex)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = dex_colours, labels = c(untrt = "Untreated", trt = "Dexamethasone")) +
  labs(title = "Number of genes with at least one count", x = NULL, y = "Genes detected", fill = "Treatment") +
  theme_lab() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
print(p_det)
save_png(p_det, file.path(fig_dir, "fig01b_genes_detected.png"), width = 8.5, height = 5.5)
"""
    ),
    md(
        """
## 5. Filtering and median-of-ratios normalisation

Genes with very low counts carry little information and inflate the multiple-testing burden. We keep genes with at least 10 counts in at least four samples (the size of one treatment arm).

DESeq2 size factors use the median-of-ratios method. For each gene, the geometric mean across samples is the reference. Each sample's size factor is the median of its ratios to that reference. The method assumes that most genes are not differentially expressed, so the median ratio reflects sequencing depth rather than biology.
"""
    ),
    code(
        """
keep <- filter_low_counts(counts_raw, min_count = 10, min_samples = 4)
cat(sprintf("Genes before filter: %d; after filter: %d\\n", nrow(counts_raw), sum(keep)))

dds <- DESeqDataSet(se[keep, ], design = ~ cell + dex)
dds$dex <- relevel(dds$dex, ref = "untrt")
dds <- estimateSizeFactors(dds)

sf <- data.frame(
  sample = colnames(dds),
  cell = as.character(dds$cell),
  dex = as.character(dds$dex),
  size_factor = sizeFactors(dds),
  library_size = colSums(counts(dds)),
  stringsAsFactors = FALSE
)
write.csv(sf, file.path(res_dir, "size_factors.csv"), row.names = FALSE)
print(sf)

p_sf <- ggplot(sf, aes(x = library_size / 1e6, y = size_factor, colour = dex, shape = cell)) +
  geom_point(size = 3.5) +
  scale_colour_manual(values = dex_colours, labels = c(untrt = "Untreated", trt = "Dexamethasone")) +
  labs(
    title = "DESeq2 median-of-ratios size factors track library size",
    subtitle = "Size factors near 1 indicate libraries that do not need extreme scaling",
    x = "Library size (millions of filtered counts)", y = "Size factor",
    colour = "Treatment", shape = "Cell line"
  ) +
  theme_lab()
print(p_sf)
save_png(p_sf, file.path(fig_dir, "fig02_size_factors.png"), width = 8, height = 5.5)
"""
    ),
    md(
        """
## 6. Variance-stabilising transform, PCA, and sample clustering

RNA-seq variance grows with the mean. PCA and clustering on raw or log counts are therefore dominated by highly expressed genes. The variance-stabilising transform (VST) shrinks that mean-variance trend so that distances between samples are more comparable across the dynamic range.

We use a **blind** VST for QC: the transformation is estimated without using the treatment labels. That keeps the QC plots from being tuned to the contrast we later test.

**What we want to see**
- After VST, the standard deviation is roughly flat across mean expression.
- Treated and untreated samples separate.
- No single library sits far from the others.
- Cell line remains visible, which is why the DE model must block on it.
"""
    ),
    code(
        """
mean_sd_frame <- function(mat, label) {
  data.frame(
    rank_mean = rank(rowMeans(mat), ties.method = "average"),
    sd = matrixStats::rowSds(mat),
    transform = label,
    stringsAsFactors = FALSE
  )
}

vsd <- vst(dds, blind = TRUE)
ms_before <- mean_sd_frame(log2(counts(dds, normalized = TRUE) + 1), "log2(normalised counts + 1)")
ms_after <- mean_sd_frame(assay(vsd), "Variance-stabilising transform")
ms_df <- rbind(ms_before, ms_after)
ms_df$transform <- factor(ms_df$transform, levels = c("log2(normalised counts + 1)", "Variance-stabilising transform"))

p_ms <- ggplot(ms_df, aes(x = rank_mean, y = sd)) +
  geom_point(alpha = 0.15, size = 0.6, colour = "#4C78A8") +
  geom_smooth(method = "loess", se = FALSE, colour = "#E45756", linewidth = 0.7, span = 0.3) +
  facet_wrap(~ transform, scales = "free_y") +
  labs(
    title = "Variance-stabilising transform flattens the mean-SD trend",
    subtitle = "Left: log2 normalised counts. Right: VST. A flat red curve is the diagnostic we want before PCA.",
    x = "Rank of mean expression", y = "Standard deviation across samples"
  ) +
  theme_lab()
print(p_ms)
save_png(p_ms, file.path(fig_dir, "fig03_mean_sd_vst.png"), width = 10, height = 5.2)

vsd_mat <- assay(vsd)
sample_cor <- cor(vsd_mat, method = "pearson")
write.csv(sample_cor, file.path(res_dir, "sample_correlation.csv"))

ann <- data.frame(
  Treatment = ifelse(coldata[colnames(vsd_mat), "dex"] == "trt", "Dexamethasone", "Untreated"),
  CellLine = as.character(coldata[colnames(vsd_mat), "cell"]),
  row.names = colnames(vsd_mat)
)
ann_colours <- list(
  Treatment = c(Untreated = dex_colours[["untrt"]], Dexamethasone = dex_colours[["trt"]]),
  CellLine = cell_colours
)

pheatmap(
  sample_cor,
  annotation_col = ann, annotation_row = ann, annotation_colors = ann_colours,
  color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
  main = "Sample correlation (VST, Pearson)", fontsize = 10
)
png(file.path(fig_dir, "fig04_sample_correlation.png"), width = 8, height = 7, units = "in", res = 300)
pheatmap(
  sample_cor,
  annotation_col = ann, annotation_row = ann, annotation_colors = ann_colours,
  color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
  main = "Sample correlation (VST, Pearson)", fontsize = 10
)
dev.off()

sample_dist <- dist(t(vsd_mat))
pheatmap(
  as.matrix(sample_dist),
  annotation_col = ann, annotation_colors = ann_colours,
  clustering_distance_rows = sample_dist, clustering_distance_cols = sample_dist,
  color = colorRampPalette(rev(brewer.pal(9, "Blues")))(100),
  main = "Sample clustering on Euclidean distance of VST counts", fontsize = 10
)
png(file.path(fig_dir, "fig05_sample_clustering.png"), width = 8, height = 6, units = "in", res = 300)
pheatmap(
  as.matrix(sample_dist),
  annotation_col = ann, annotation_colors = ann_colours,
  clustering_distance_rows = sample_dist, clustering_distance_cols = sample_dist,
  color = colorRampPalette(rev(brewer.pal(9, "Blues")))(100),
  main = "Sample clustering on Euclidean distance of VST counts", fontsize = 10
)
dev.off()

pca <- prcomp(t(vsd_mat), center = TRUE, scale. = FALSE)
pct <- 100 * (pca$sdev^2) / sum(pca$sdev^2)
pca_df <- as.data.frame(pca$x[, 1:3]) %>%
  rownames_to_column("sample") %>%
  mutate(
    cell = as.character(coldata[sample, "cell"]),
    dex = factor(as.character(coldata[sample, "dex"]), levels = c("untrt", "trt"))
  )
write.csv(data.frame(PC = paste0("PC", seq_along(pct)), variance_percent = pct),
          file.path(res_dir, "pca_variance.csv"), row.names = FALSE)
write.csv(pca_df, file.path(res_dir, "pca_coordinates.csv"), row.names = FALSE)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, colour = dex, shape = cell)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = cell), size = 3, show.legend = FALSE, max.overlaps = 20) +
  scale_colour_manual(values = dex_colours, labels = c(untrt = "Untreated", trt = "Dexamethasone")) +
  labs(
    title = "PCA of VST-transformed counts",
    subtitle = sprintf("PC1 %.1f%% and PC2 %.1f%% of variance; treatment separates on PC1, cell line N080611 is offset on PC2", pct[1], pct[2]),
    x = sprintf("PC1 (%.1f%%)", pct[1]), y = sprintf("PC2 (%.1f%%)", pct[2]),
    colour = "Treatment", shape = "Cell line"
  ) +
  theme_lab()
print(p_pca)
save_png(p_pca, file.path(fig_dir, "fig06_pca.png"), width = 8.5, height = 6)
"""
    ),
    md(
        """
## 7. Paired DESeq2 model

DESeq2 models each gene's counts with a negative binomial distribution. The mean depends on sequencing depth and on the experimental design. Dispersion (extra-Poisson variation) is estimated gene-wise, then shrunk toward a mean-dispersion trend.

**Primary model:** `~ cell + dex`

- `cell` absorbs baseline differences among the four donors.
- `dex` estimates the within-donor dexamethasone effect.
- Untreated is the reference, so a positive log2 fold change means higher expression after treatment.

**Sensitivity model:** `~ dex`, which ignores pairing. If pairing is real, the unpaired model should be less powerful because donor differences leak into the residual variance.

**Assumptions checked below**
- Dispersion estimates follow a decreasing trend with mean expression.
- Cook's distances flag genes driven by a single sample.
- A paired design is justified by the PCA and by the gain in discoveries versus the unpaired model.
"""
    ),
    code(
        """
dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"), alpha = 0.05)
coef_name <- grep("dex", resultsNames(dds), value = TRUE)
coef_name <- coef_name[length(coef_name)]
cat("Shrinking coefficient:", coef_name, "\\n")
res_shr <- lfcShrink(dds, coef = coef_name, type = "apeglm")

dds_unpaired <- DESeqDataSet(se[keep, ], design = ~ dex)
dds_unpaired$dex <- relevel(dds_unpaired$dex, ref = "untrt")
dds_unpaired <- DESeq(dds_unpaired)
res_unpaired <- results(dds_unpaired, contrast = c("dex", "trt", "untrt"), alpha = 0.05)

plotDispEsts(dds, main = "DESeq2 dispersion estimates (paired model)")
png(file.path(fig_dir, "fig07_dispersion.png"), width = 7.5, height = 6, units = "in", res = 300)
plotDispEsts(dds, main = "DESeq2 dispersion estimates (paired model)")
dev.off()

cooks <- assays(dds)[["cooks"]]
max_cooks <- apply(cooks, 1, max, na.rm = TRUE)
cooks_df <- data.frame(gene = names(max_cooks), max_cooks = as.numeric(max_cooks))
write.csv(cooks_df %>% arrange(desc(max_cooks)) %>% slice_head(n = 25),
          file.path(res_dir, "top_cooks_genes.csv"), row.names = FALSE)
cat("Largest Cook's distance:", max(max_cooks, na.rm = TRUE), "\\n")
print(summary(res))
"""
    ),
    md(
        """
## 8. Multiple testing and Benjamini-Hochberg FDR

We test thousands of genes. If every gene were null, a raw p-value cutoff of 0.05 would still call about 5% of tests significant. With ~16,000 tested genes that is hundreds of false leads.

The **Benjamini-Hochberg** procedure controls the false discovery rate (FDR): among the genes declared significant, the expected fraction of true nulls is at most 5%. That is the right error rate for a screen that will be followed by pathway analysis and targeted validation. Bonferroni control of the family-wise error rate is stricter and discards many true glucocorticoid targets.

The p-value histogram is a diagnostic: a peak near zero plus a fairly flat background is what a mixture of DE and null genes looks like. Independent filtering in DESeq2 sets some low-count p-values to `NA` so they do not consume FDR budget.
"""
    ),
    code(
        """
n_tested <- sum(!is.na(res$pvalue))
n_p05 <- sum(res$pvalue < 0.05, na.rm = TRUE)
n_padj05 <- sum(res$padj < 0.05, na.rm = TRUE)
n_padj01 <- sum(res$padj < 0.01, na.rm = TRUE)
n_bonf <- sum(res$pvalue < 0.05 / n_tested, na.rm = TRUE)
expected_fp_uncorrected <- 0.05 * n_tested

annot <- map_ensembl_annotation(rownames(res))
res_tbl <- as.data.frame(res) %>%
  rownames_to_column("ensembl") %>%
  mutate(
    log2FoldChange_shrunk = res_shr$log2FoldChange,
    lfcSE_shrunk = res_shr$lfcSE
  ) %>%
  left_join(annot, by = "ensembl")
ci <- wald_ci(res_tbl$log2FoldChange_shrunk, res_tbl$lfcSE_shrunk)
res_tbl$lfc_ci_low <- ci$lfc_ci_low
res_tbl$lfc_ci_high <- ci$lfc_ci_high
res_tbl <- res_tbl %>% arrange(padj, desc(abs(log2FoldChange_shrunk)))
write.csv(res_tbl, file.path(res_dir, "deseq2_results_paired.csv"), row.names = FALSE)

sig <- res_tbl %>% filter(!is.na(padj), padj < 0.05)
sig_up <- sig %>% filter(log2FoldChange_shrunk > 0)
sig_down <- sig %>% filter(log2FoldChange_shrunk < 0)
sig_lfc1 <- sig %>% filter(abs(log2FoldChange_shrunk) >= 1)
write.csv(sig %>% slice_head(n = 50), file.path(res_dir, "top50_de_genes.csv"), row.names = FALSE)

cat(sprintf("Genes tested (non-NA p-value): %d\\n", n_tested))
cat(sprintf("Raw p < 0.05: %d\\n", n_p05))
cat(sprintf("Expected false positives if every gene were null and we used p < 0.05: %.0f\\n", expected_fp_uncorrected))
cat(sprintf("BH FDR < 0.05: %d  (up %d, down %d)\\n", n_padj05, nrow(sig_up), nrow(sig_down)))
cat(sprintf("BH FDR < 0.01: %d\\n", n_padj01))
cat(sprintf("Bonferroni 0.05: %d\\n", n_bonf))
cat(sprintf("FDR < 0.05 and |shrunken LFC| >= 1: %d\\n", nrow(sig_lfc1)))

print(head(sig[, c("symbol", "baseMean", "log2FoldChange_shrunk", "lfc_ci_low", "lfc_ci_high", "padj")], 12))

p_hist <- ggplot(data.frame(pvalue = res$pvalue[!is.na(res$pvalue)]), aes(x = pvalue)) +
  geom_histogram(bins = 40, fill = "#4C78A8", colour = "white") +
  geom_hline(yintercept = n_tested / 40, linetype = "dashed", colour = "grey30") +
  labs(
    title = "Raw p-value histogram for the paired dexamethasone contrast",
    subtitle = "A peak near zero sits on a roughly flat background, consistent with a mixture of null and DE genes",
    x = "Unadjusted p-value", y = "Number of genes"
  ) +
  theme_lab()
print(p_hist)
save_png(p_hist, file.path(fig_dir, "fig08_pvalue_histogram.png"), width = 8, height = 5.5)
"""
    ),
    md(
        """
## 9. Log-fold-change shrinkage, MA plot, and volcano plot

Maximum-likelihood fold changes are noisy for weakly expressed genes: a handful of counts can produce a large ratio. **apeglm** shrinkage pulls those unstable estimates toward zero while leaving well-supported large effects intact. Ranking genes for follow-up by shrunken fold change is more reliable than ranking by the raw MLE.

Approximate 95% Wald intervals are `shrunken LFC ± 1.96 × SE`. They describe uncertainty in the effect size, not a second hypothesis test.

The MA plot shows shrunken fold change against mean expression. The volcano plot puts shrunken fold change against the raw p-value; colour marks BH FDR < 5%. `CRISPLD2` is labelled because Himes et al. validated it as a glucocorticoid-responsive gene.
"""
    ),
    code(
        """
ma_df <- res_tbl %>%
  mutate(significant = !is.na(padj) & padj < 0.05)

p_ma <- ggplot(ma_df, aes(x = baseMean, y = log2FoldChange_shrunk, colour = significant)) +
  geom_point(alpha = 0.45, size = 0.9) +
  scale_x_log10() +
  scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = "#E45756"), labels = c("FDR >= 5%", "FDR < 5%")) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  labs(
    title = "MA plot with apeglm-shrunken log2 fold changes",
    subtitle = "Shrinkage pulls noisy low-count fold changes toward zero",
    x = "Mean of normalised counts",
    y = "Shrunken log2 fold change (dexamethasone / untreated)",
    colour = NULL
  ) +
  theme_lab()
print(p_ma)
save_png(p_ma, file.path(fig_dir, "fig09_ma_plot.png"), width = 8, height = 6)

label_genes <- ma_df %>%
  filter(!is.na(padj), padj < 0.05, !is.na(symbol)) %>%
  arrange(padj) %>%
  slice_head(n = 12)
crispld2 <- ma_df %>% filter(symbol == "CRISPLD2")
label_genes <- bind_rows(label_genes, crispld2) %>% distinct(ensembl, .keep_all = TRUE)

p_volcano <- ggplot(ma_df, aes(x = log2FoldChange_shrunk, y = -log10(pvalue))) +
  geom_point(aes(colour = significant), alpha = 0.5, size = 1) +
  scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = "#E45756"), labels = c("FDR >= 5%", "FDR < 5%")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_text_repel(data = label_genes, aes(label = symbol), size = 3, max.overlaps = 30, min.segment.length = 0) +
  labs(
    title = "Volcano plot: dexamethasone versus untreated",
    subtitle = "Y-axis uses raw p-values; colour marks BH FDR < 5%. Labels are the strongest hits plus CRISPLD2.",
    x = "Shrunken log2 fold change", y = expression(-log[10](raw~p-value)), colour = NULL
  ) +
  theme_lab()
print(p_volcano)
save_png(p_volcano, file.path(fig_dir, "fig10_volcano.png"), width = 8.5, height = 6.5)

p_shrink <- ggplot(ma_df, aes(x = log2FoldChange, y = log2FoldChange_shrunk)) +
  geom_point(alpha = 0.25, size = 0.8, colour = "#4C78A8") +
  geom_abline(slope = 1, intercept = 0, colour = "grey30", linewidth = 0.4) +
  labs(
    title = "apeglm shrinkage reduces extreme fold changes for noisy genes",
    x = "Unshrunken MLE log2 fold change", y = "Shrunken log2 fold change"
  ) +
  theme_lab()
print(p_shrink)
save_png(p_shrink, file.path(fig_dir, "fig11_lfc_shrinkage.png"), width = 7, height = 6)

crispld2_row <- res_tbl %>% filter(symbol == "CRISPLD2")
print(crispld2_row[, c("symbol", "baseMean", "log2FoldChange_shrunk", "lfc_ci_low", "lfc_ci_high", "pvalue", "padj")])
"""
    ),
    md(
        """
## 10. Heatmap of the strongest genes and the value of pairing

The heatmap shows the 30 genes with the smallest BH-adjusted p-values, using row-scaled VST values. Samples should split by treatment if the top hits are consistent across donors.

The bar chart compares the paired and unpaired models at the same FDR threshold. Blocking on cell line is the statistically appropriate analysis for this design.
"""
    ),
    code(
        """
top_n <- 30
top_genes <- sig %>% arrange(padj) %>% slice_head(n = top_n)
mat <- assay(vsd)[top_genes$ensembl, , drop = FALSE]
rownames(mat) <- ifelse(is.na(top_genes$symbol) | top_genes$symbol == "", top_genes$ensembl, top_genes$symbol)
mat_scaled <- t(scale(t(mat)))

pheatmap(
  mat_scaled, annotation_col = ann, annotation_colors = ann_colours,
  color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
  main = sprintf("Top %d genes by BH-adjusted p-value (row-scaled VST)", top_n),
  fontsize_row = 8, fontsize_col = 9, border_color = NA
)
png(file.path(fig_dir, "fig12_heatmap_top_genes.png"), width = 8.5, height = 9, units = "in", res = 300)
pheatmap(
  mat_scaled, annotation_col = ann, annotation_colors = ann_colours,
  color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
  main = sprintf("Top %d genes by BH-adjusted p-value (row-scaled VST)", top_n),
  fontsize_row = 8, fontsize_col = 9, border_color = NA
)
dev.off()

pair_cmp <- data.frame(
  model = c("Paired (~ cell + dex)", "Unpaired (~ dex)"),
  genes_tested = c(sum(!is.na(res$pvalue)), sum(!is.na(res_unpaired$pvalue))),
  fdr_5pct = c(sum(res$padj < 0.05, na.rm = TRUE), sum(res_unpaired$padj < 0.05, na.rm = TRUE)),
  fdr_5pct_lfc1 = c(
    sum(res$padj < 0.05 & abs(res_shr$log2FoldChange) >= 1, na.rm = TRUE),
    sum(res_unpaired$padj < 0.05 & abs(res_unpaired$log2FoldChange) >= 1, na.rm = TRUE)
  )
)
write.csv(pair_cmp, file.path(res_dir, "paired_vs_unpaired.csv"), row.names = FALSE)
print(pair_cmp)

p_pair <- ggplot(pair_cmp, aes(x = model, y = fdr_5pct, fill = model)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_text(aes(label = fdr_5pct), vjust = -0.4, size = 4) +
  scale_fill_manual(values = c("#4C78A8", "#9D9D9D")) +
  labs(
    title = "Blocking on cell line recovers more differentially expressed genes",
    subtitle = "Same count filter and BH FDR 5% threshold; pairing removes donor-to-donor baseline variation",
    x = NULL, y = "Genes with FDR < 5%"
  ) +
  ylim(0, max(pair_cmp$fdr_5pct) * 1.15) +
  theme_lab()
print(p_pair)
save_png(p_pair, file.path(fig_dir, "fig13_paired_vs_unpaired.png"), width = 8, height = 5.5)
"""
    ),
    md(
        """
## 11. Gene-set and pathway enrichment

Two complementary views:

1. **Over-representation analysis (ORA)** with `clusterProfiler::enrichGO`. Input: genes with BH FDR < 5% and absolute shrunken log2 fold change ≥ 1, split into induced and repressed sets. The universe is all tested genes that map to an Entrez ID. GO biological-process p-values are BH-adjusted.

2. **Gene set enrichment analysis (GSEA)** on MSigDB Hallmark sets, ranked by the paired Wald statistic. GSEA uses the full ranked list, so it can detect coordinated modest shifts that ORA misses. Hallmark sets are downloaded from the Broad Institute GMT files.

**Caveats.** GO terms overlap, so the top hits are not independent discoveries. Hallmark labels are coarse: a set named for TNF signalling also contains glucocorticoid-induced feedback genes such as `DUSP1` and `NFKBIA`. Enrichment is hypothesis-generating, not proof of pathway activity in patients.
"""
    ),
    code(
        """
universe <- unique(na.omit(res_tbl$entrez))
up_ids <- unique(na.omit(sig_up$entrez[sig_up$log2FoldChange_shrunk >= 1]))
down_ids <- unique(na.omit(sig_down$entrez[sig_down$log2FoldChange_shrunk <= -1]))
cat(sprintf("ORA universe: %d Entrez IDs; induced set: %d; repressed set: %d\\n",
            length(universe), length(up_ids), length(down_ids)))

run_go <- function(ids, universe) {
  if (length(ids) < 10) return(NULL)
  enrichGO(
    gene = ids, universe = universe, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
    ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.10, readable = TRUE
  )
}

ego_up <- run_go(up_ids, universe)
ego_down <- run_go(down_ids, universe)

if (!is.null(ego_up) && nrow(as.data.frame(ego_up)) > 0) {
  write.csv(as.data.frame(ego_up), file.path(res_dir, "go_bp_up.csv"), row.names = FALSE)
  print(head(as.data.frame(ego_up)[, c("ID", "Description", "Count", "p.adjust")], 8))
  p_go_up <- dotplot(ego_up, showCategory = 12) +
    ggtitle("GO biological process: genes induced by dexamethasone") +
    theme_lab(11)
  print(p_go_up)
  save_png(p_go_up, file.path(fig_dir, "fig14_go_up.png"), width = 9.5, height = 7)
}

if (!is.null(ego_down) && nrow(as.data.frame(ego_down)) > 0) {
  write.csv(as.data.frame(ego_down), file.path(res_dir, "go_bp_down.csv"), row.names = FALSE)
  print(head(as.data.frame(ego_down)[, c("ID", "Description", "Count", "p.adjust")], 8))
  p_go_down <- dotplot(ego_down, showCategory = 12) +
    ggtitle("GO biological process: genes repressed by dexamethasone") +
    theme_lab(11)
  print(p_go_down)
  save_png(p_go_down, file.path(fig_dir, "fig15_go_down.png"), width = 9.5, height = 7)
}

rank_tbl <- res_tbl %>%
  filter(!is.na(stat), !is.na(entrez)) %>%
  group_by(entrez) %>%
  slice_max(order_by = abs(stat), n = 1, with_ties = FALSE) %>%
  ungroup()
ranks <- rank_tbl$stat
names(ranks) <- rank_tbl$entrez
ranks <- sort(ranks, decreasing = TRUE)

hallmark <- load_hallmark_pathways(cache_dir = data_dir)
pathways <- hallmark$pathways
cat("Hallmark source:", hallmark$source, "\\n")

set.seed(20270101)
fg <- fgsea(pathways = pathways, stats = ranks, minSize = 10, maxSize = 500)
fg <- fg %>% arrange(padj, desc(abs(NES)))
fg_out <- fg %>% mutate(leadingEdge = vapply(leadingEdge, function(x) paste(x, collapse = ";"), character(1)))
write.csv(as.data.frame(fg_out), file.path(res_dir, "hallmark_gsea.csv"), row.names = FALSE)
print(fg %>% dplyr::select(pathway, NES, padj) %>% filter(padj < 0.05))

fg_plot <- fg %>%
  filter(!is.na(padj), padj < 0.05) %>%
  mutate(
    pathway = gsub("^HALLMARK_", "", pathway),
    pathway = gsub("_", " ", pathway),
    direction = ifelse(NES > 0, "Induced", "Repressed")
  ) %>%
  arrange(NES)
fg_plot$pathway <- factor(fg_plot$pathway, levels = fg_plot$pathway)

if (nrow(fg_plot) > 0) {
  p_hall <- ggplot(fg_plot, aes(x = NES, y = pathway, fill = direction)) +
    geom_col(width = 0.75) +
    scale_fill_manual(values = c(Induced = "#E45756", Repressed = "#4C78A8")) +
    labs(
      title = "MSigDB Hallmark gene sets after dexamethasone",
      subtitle = "GSEA on the paired Wald statistic; bars are sets with BH FDR < 5%",
      x = "Normalised enrichment score", y = NULL, fill = NULL
    ) +
    theme_lab(11)
  print(p_hall)
  save_png(p_hall, file.path(fig_dir, "fig16_hallmark_gsea.png"), width = 10, height = max(6, 0.32 * nrow(fg_plot) + 2))
}
"""
    ),
    md(
        """
## 12. Stakeholder summary, limitations, and session information

**How to read the result.** Dexamethasone produces a large, donor-consistent transcriptional response in these airway smooth muscle cultures. Canonical glucocorticoid targets, including `CRISPLD2`, `DUSP1`, `KLF15`, `PER1`, and `FKBP5`, are strongly induced. Pathway results mix expected hormone-response programmes with broader metabolic and signalling sets; those labels need gene-level inspection before any mechanistic claim.

**Limitations**
- Four male donor cell lines, not a clinical cohort. The inference is about these cultures under 1 µM dexamethasone for 18 hours.
- Gene-level counts ignore isoform switches.
- n = 4 pairs limits the ability to detect modest interactions or donor-specific responses.
- BH FDR assumes independence or positive dependence. Gene-gene correlation can make the realised FDR differ from the nominal 5%.
- No orthogonal assay is re-analysed here; Himes et al. did validate selected genes by qPCR and protein blot.
- Enrichment depends on current GO and Hallmark membership.

The confidence intervals reported for fold changes are Wald intervals from the apeglm posterior standard errors. They are not a substitute for a second biological cohort.
"""
    ),
    code(
        """
summary_lines <- c(
  sprintf("data_source: %s", loaded$source),
  sprintf("n_samples: %d", ncol(counts_raw)),
  sprintf("n_genes_raw: %d", nrow(counts_raw)),
  sprintf("n_genes_filtered: %d", sum(keep)),
  sprintf("n_tested: %d", n_tested),
  sprintf("n_pvalue_lt_0.05: %d", n_p05),
  sprintf("n_fdr_lt_0.05: %d", n_padj05),
  sprintf("n_fdr05_up: %d", nrow(sig_up)),
  sprintf("n_fdr05_down: %d", nrow(sig_down)),
  sprintf("n_fdr05_abs_shrunk_lfc_ge_1: %d", nrow(sig_lfc1)),
  sprintf("unpaired_fdr_lt_0.05: %d", sum(res_unpaired$padj < 0.05, na.rm = TRUE)),
  sprintf("pca_pc1_percent: %.2f", pct[1]),
  sprintf("pca_pc2_percent: %.2f", pct[2])
)
if (nrow(crispld2_row) == 1) {
  summary_lines <- c(
    summary_lines,
    sprintf("CRISPLD2_shrunk_lfc: %.3f", crispld2_row$log2FoldChange_shrunk),
    sprintf("CRISPLD2_95CI: %.3f to %.3f", crispld2_row$lfc_ci_low, crispld2_row$lfc_ci_high),
    sprintf("CRISPLD2_padj: %.3e", crispld2_row$padj)
  )
}
writeLines(summary_lines, file.path(res_dir, "headline_metrics.txt"))
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo.txt"))
cat(paste(summary_lines, collapse = "\\n"), "\\n")
sessionInfo()
"""
    ),
]

nb = {
    "nbformat": 4,
    "nbformat_minor": 5,
    "metadata": {
        "kernelspec": {
            "display_name": "R",
            "language": "R",
            "name": "ir",
        },
        "language_info": {
            "name": "R",
            "codemirror_mode": "r",
            "pygments_lexer": "r",
            "file_extension": ".r",
            "mimetype": "text/x-r-source",
        },
    },
    "cells": cells,
}

out = ROOT / "notebooks" / "analysis.ipynb"
out.write_text(json.dumps(nb, indent=1))
print(f"Wrote {out} with {len(cells)} cells")
