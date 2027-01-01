#!/usr/bin/env Rscript
# Paired DESeq2 analysis of dexamethasone-treated airway smooth muscle cells.
# Run from the repository root: Rscript R/run_analysis.R

args_root <- tryCatch(
  {
    cmd <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", cmd, value = TRUE)
    if (length(file_arg) == 1) {
      normalizePath(file.path(dirname(sub("^--file=", "", file_arg)), ".."))
    } else {
      getwd()
    }
  },
  error = function(e) getwd()
)
setwd(args_root)

source(file.path("R", "helpers.R"))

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

message("Loading airway dataset...")
loaded <- load_airway_counts(data_dir = data_dir)
se <- loaded$se
coldata <- prepare_coldata(se)
SummarizedExperiment::colData(se)$dex <- coldata$dex
SummarizedExperiment::colData(se)$cell <- coldata$cell

counts_raw <- as.matrix(SummarizedExperiment::assay(se, "counts"))
storage.mode(counts_raw) <- "integer"

# Persist a compact copy for offline inspection (well under 20 MB).
saveRDS(se, file.path(data_dir, "airway_se.rds"), compress = "xz")

qc <- qc_table(counts_raw, coldata)
utils::write.csv(qc, file.path(res_dir, "qc_library_sizes.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# QC figures
# ---------------------------------------------------------------------------
qc_plot_df <- qc %>%
  mutate(
    sample_label = paste(cell, dex, sep = "\n"),
    dex = factor(dex, levels = c("untrt", "trt"))
  )

p_lib <- ggplot(qc_plot_df, aes(x = reorder(sample, library_size), y = library_size / 1e6, fill = dex)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = dex_colours, labels = c(untrt = "Untreated", trt = "Dexamethasone")) +
  labs(
    title = "Library sizes vary about two-fold across the eight RNA-seq samples",
    subtitle = "Himes et al. 2014 airway smooth muscle; GSE52778. Size-factor normalisation accounts for depth.",
    x = NULL,
    y = "Mapped reads (millions)",
    fill = "Treatment"
  ) +
  theme_lab() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
save_png(p_lib, file.path(fig_dir, "fig01_library_sizes.png"), width = 8.5, height = 5.5)

p_det <- ggplot(qc_plot_df, aes(x = reorder(sample, genes_detected), y = genes_detected, fill = dex)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = dex_colours, labels = c(untrt = "Untreated", trt = "Dexamethasone")) +
  labs(
    title = "Number of genes with at least one count",
    x = NULL,
    y = "Genes detected",
    fill = "Treatment"
  ) +
  theme_lab() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
save_png(p_det, file.path(fig_dir, "fig01b_genes_detected.png"), width = 8.5, height = 5.5)

# ---------------------------------------------------------------------------
# Filter, DESeq2 object, size-factor normalisation
# ---------------------------------------------------------------------------
keep <- filter_low_counts(counts_raw, min_count = 10, min_samples = 4)
message(sprintf("Genes before filter: %d; after filter: %d", nrow(counts_raw), sum(keep)))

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
utils::write.csv(sf, file.path(res_dir, "size_factors.csv"), row.names = FALSE)

p_sf <- ggplot(sf, aes(x = library_size / 1e6, y = size_factor, colour = dex, shape = cell)) +
  geom_point(size = 3.5) +
  scale_colour_manual(values = dex_colours, labels = c(untrt = "Untreated", trt = "Dexamethasone")) +
  labs(
    title = "DESeq2 median-of-ratios size factors track library size",
    subtitle = "Size factors near 1 indicate libraries that do not need extreme scaling",
    x = "Library size (millions of filtered counts)",
    y = "Size factor",
    colour = "Treatment",
    shape = "Cell line"
  ) +
  theme_lab()
save_png(p_sf, file.path(fig_dir, "fig02_size_factors.png"), width = 8, height = 5.5)

# Mean-SD before and after VST (assumption check: variance stabilisation)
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
ms_df$transform <- factor(
  ms_df$transform,
  levels = c("log2(normalised counts + 1)", "Variance-stabilising transform")
)

p_ms <- ggplot(ms_df, aes(x = rank_mean, y = sd)) +
  geom_point(alpha = 0.15, size = 0.6, colour = "#4C78A8") +
  geom_smooth(method = "loess", se = FALSE, colour = "#E45756", linewidth = 0.7, span = 0.3) +
  facet_wrap(~ transform, scales = "free_y") +
  labs(
    title = "Variance-stabilising transform flattens the mean-SD trend",
    subtitle = "Left: log2 normalised counts. Right: VST. A flat red curve is the diagnostic we want before PCA.",
    x = "Rank of mean expression",
    y = "Standard deviation across samples"
  ) +
  theme_lab()
save_png(p_ms, file.path(fig_dir, "fig03_mean_sd_vst.png"), width = 10, height = 5.2)

# ---------------------------------------------------------------------------
# Sample distances, clustering, PCA
# ---------------------------------------------------------------------------
vsd_mat <- assay(vsd)
sample_cor <- cor(vsd_mat, method = "pearson")
utils::write.csv(sample_cor, file.path(res_dir, "sample_correlation.csv"))

ann <- data.frame(
  Treatment = ifelse(coldata[colnames(vsd_mat), "dex"] == "trt", "Dexamethasone", "Untreated"),
  CellLine = as.character(coldata[colnames(vsd_mat), "cell"]),
  row.names = colnames(vsd_mat)
)
ann_colours <- list(
  Treatment = c(Untreated = dex_colours[["untrt"]], Dexamethasone = dex_colours[["trt"]]),
  CellLine = cell_colours
)

png(file.path(fig_dir, "fig04_sample_correlation.png"), width = 8, height = 7, units = "in", res = 300)
pheatmap(
  sample_cor,
  annotation_col = ann,
  annotation_row = ann,
  annotation_colors = ann_colours,
  color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
  main = "Sample correlation (VST, Pearson)",
  fontsize = 10
)
dev.off()

sample_dist <- dist(t(vsd_mat))
png(file.path(fig_dir, "fig05_sample_clustering.png"), width = 8, height = 6, units = "in", res = 300)
pheatmap(
  as.matrix(sample_dist),
  annotation_col = ann,
  annotation_colors = ann_colours,
  clustering_distance_rows = sample_dist,
  clustering_distance_cols = sample_dist,
  color = colorRampPalette(rev(brewer.pal(9, "Blues")))(100),
  main = "Sample clustering on Euclidean distance of VST counts",
  fontsize = 10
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
utils::write.csv(
  data.frame(PC = paste0("PC", seq_along(pct)), variance_percent = pct),
  file.path(res_dir, "pca_variance.csv"),
  row.names = FALSE
)
utils::write.csv(pca_df, file.path(res_dir, "pca_coordinates.csv"), row.names = FALSE)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, colour = dex, shape = cell)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = cell), size = 3, show.legend = FALSE, max.overlaps = 20) +
  scale_colour_manual(values = dex_colours, labels = c(untrt = "Untreated", trt = "Dexamethasone")) +
  labs(
    title = "PCA of VST-transformed counts",
    subtitle = sprintf(
      "PC1 %.1f%% and PC2 %.1f%% of variance; treatment separates on PC1, cell line N080611 is offset on PC2",
      pct[1], pct[2]
    ),
    x = sprintf("PC1 (%.1f%%)", pct[1]),
    y = sprintf("PC2 (%.1f%%)", pct[2]),
    colour = "Treatment",
    shape = "Cell line"
  ) +
  theme_lab()
save_png(p_pca, file.path(fig_dir, "fig06_pca.png"), width = 8.5, height = 6)

# ---------------------------------------------------------------------------
# Paired DESeq2 model
# ---------------------------------------------------------------------------
message("Fitting paired DESeq2 model: ~ cell + dex")
dds <- DESeq(dds)
res <- results(dds, contrast = c("dex", "trt", "untrt"), alpha = 0.05)
coef_name <- grep("dex", resultsNames(dds), value = TRUE)
coef_name <- coef_name[length(coef_name)]
message("Shrinking coefficient: ", coef_name)
res_shr <- lfcShrink(dds, coef = coef_name, type = "apeglm")

# Unpaired sensitivity model
dds_unpaired <- DESeqDataSet(se[keep, ], design = ~ dex)
dds_unpaired$dex <- relevel(dds_unpaired$dex, ref = "untrt")
dds_unpaired <- DESeq(dds_unpaired)
res_unpaired <- results(dds_unpaired, contrast = c("dex", "trt", "untrt"), alpha = 0.05)

png(file.path(fig_dir, "fig07_dispersion.png"), width = 7.5, height = 6, units = "in", res = 300)
plotDispEsts(dds, main = "DESeq2 dispersion estimates (paired model)")
dev.off()

# Cook's distance diagnostic
cooks <- assays(dds)[["cooks"]]
max_cooks <- apply(cooks, 1, max, na.rm = TRUE)
cooks_df <- data.frame(
  gene = names(max_cooks),
  max_cooks = as.numeric(max_cooks)
)
utils::write.csv(
  cooks_df %>% arrange(desc(max_cooks)) %>% slice_head(n = 25),
  file.path(res_dir, "top_cooks_genes.csv"),
  row.names = FALSE
)

# ---------------------------------------------------------------------------
# Multiple testing summaries
# ---------------------------------------------------------------------------
n_tested <- sum(!is.na(res$pvalue))
n_p05 <- sum(res$pvalue < 0.05, na.rm = TRUE)
n_padj05 <- sum(res$padj < 0.05, na.rm = TRUE)
n_padj01 <- sum(res$padj < 0.01, na.rm = TRUE)
n_bonf <- sum(res$pvalue < 0.05 / n_tested, na.rm = TRUE)
expected_fp_uncorrected <- 0.05 * n_tested

# Use shrunken LFCs for ranking and reporting effect sizes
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

utils::write.csv(res_tbl, file.path(res_dir, "deseq2_results_paired.csv"), row.names = FALSE)

sig <- res_tbl %>% filter(!is.na(padj), padj < 0.05)
sig_up <- sig %>% filter(log2FoldChange_shrunk > 0)
sig_down <- sig %>% filter(log2FoldChange_shrunk < 0)
sig_lfc1 <- sig %>% filter(abs(log2FoldChange_shrunk) >= 1)

utils::write.csv(sig %>% slice_head(n = 50), file.path(res_dir, "top50_de_genes.csv"), row.names = FALSE)

# p-value histogram
p_hist <- ggplot(data.frame(pvalue = res$pvalue[!is.na(res$pvalue)]), aes(x = pvalue)) +
  geom_histogram(bins = 40, fill = "#4C78A8", colour = "white") +
  geom_hline(yintercept = n_tested / 40, linetype = "dashed", colour = "grey30") +
  labs(
    title = "Raw p-value histogram for the paired dexamethasone contrast",
    subtitle = "A peak near zero sits on a roughly flat background, consistent with a mixture of null and DE genes",
    x = "Unadjusted p-value",
    y = "Number of genes"
  ) +
  theme_lab()
save_png(p_hist, file.path(fig_dir, "fig08_pvalue_histogram.png"), width = 8, height = 5.5)

# ---------------------------------------------------------------------------
# MA and volcano plots (shrunken LFCs)
# ---------------------------------------------------------------------------
ma_df <- res_tbl %>%
  mutate(
    significant = !is.na(padj) & padj < 0.05,
    neglog10 = -log10(pmax(padj, 1e-300))
  )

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
save_png(p_ma, file.path(fig_dir, "fig09_ma_plot.png"), width = 8, height = 6)

label_genes <- ma_df %>%
  filter(!is.na(padj), padj < 0.05, !is.na(symbol)) %>%
  arrange(padj) %>%
  slice_head(n = 12)

# Always try to label CRISPLD2, the gene highlighted by Himes et al.
crispld2 <- ma_df %>% filter(symbol == "CRISPLD2")
label_genes <- bind_rows(label_genes, crispld2) %>% distinct(ensembl, .keep_all = TRUE)

p_volcano <- ggplot(ma_df, aes(x = log2FoldChange_shrunk, y = -log10(pvalue))) +
  geom_point(aes(colour = significant), alpha = 0.5, size = 1) +
  scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = "#E45756"), labels = c("FDR >= 5%", "FDR < 5%")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_text_repel(
    data = label_genes,
    aes(label = symbol),
    size = 3,
    max.overlaps = 30,
    min.segment.length = 0
  ) +
  labs(
    title = "Volcano plot: dexamethasone versus untreated",
    subtitle = "Y-axis uses raw p-values; colour marks BH FDR < 5%. Labels are the strongest hits plus CRISPLD2.",
    x = "Shrunken log2 fold change",
    y = expression(-log[10](raw~p-value)),
    colour = NULL
  ) +
  theme_lab()
save_png(p_volcano, file.path(fig_dir, "fig10_volcano.png"), width = 8.5, height = 6.5)

# Unshrunk vs shrunk comparison
p_shrink <- ggplot(ma_df, aes(x = log2FoldChange, y = log2FoldChange_shrunk)) +
  geom_point(alpha = 0.25, size = 0.8, colour = "#4C78A8") +
  geom_abline(slope = 1, intercept = 0, colour = "grey30", linewidth = 0.4) +
  labs(
    title = "apeglm shrinkage reduces extreme fold changes for noisy genes",
    x = "Unshrunken MLE log2 fold change",
    y = "Shrunken log2 fold change"
  ) +
  theme_lab()
save_png(p_shrink, file.path(fig_dir, "fig11_lfc_shrinkage.png"), width = 7, height = 6)

# ---------------------------------------------------------------------------
# Heatmap of top genes
# ---------------------------------------------------------------------------
top_n <- 30
top_genes <- sig %>%
  arrange(padj) %>%
  slice_head(n = top_n)
mat <- assay(vsd)[top_genes$ensembl, , drop = FALSE]
rownames(mat) <- ifelse(is.na(top_genes$symbol) | top_genes$symbol == "", top_genes$ensembl, top_genes$symbol)
mat_scaled <- t(scale(t(mat)))

png(file.path(fig_dir, "fig12_heatmap_top_genes.png"), width = 8.5, height = 9, units = "in", res = 300)
pheatmap(
  mat_scaled,
  annotation_col = ann,
  annotation_colors = ann_colours,
  color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
  main = sprintf("Top %d genes by BH-adjusted p-value (row-scaled VST)", top_n),
  fontsize_row = 8,
  fontsize_col = 9,
  border_color = NA
)
dev.off()

# ---------------------------------------------------------------------------
# Paired vs unpaired comparison
# ---------------------------------------------------------------------------
pair_cmp <- data.frame(
  model = c("Paired (~ cell + dex)", "Unpaired (~ dex)"),
  genes_tested = c(sum(!is.na(res$pvalue)), sum(!is.na(res_unpaired$pvalue))),
  fdr_5pct = c(sum(res$padj < 0.05, na.rm = TRUE), sum(res_unpaired$padj < 0.05, na.rm = TRUE)),
  fdr_5pct_lfc1 = c(
    sum(res$padj < 0.05 & abs(res_shr$log2FoldChange) >= 1, na.rm = TRUE),
    sum(res_unpaired$padj < 0.05 & abs(res_unpaired$log2FoldChange) >= 1, na.rm = TRUE)
  )
)
utils::write.csv(pair_cmp, file.path(res_dir, "paired_vs_unpaired.csv"), row.names = FALSE)

p_pair <- ggplot(pair_cmp, aes(x = model, y = fdr_5pct, fill = model)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_text(aes(label = fdr_5pct), vjust = -0.4, size = 4) +
  scale_fill_manual(values = c("#4C78A8", "#9D9D9D")) +
  labs(
    title = "Blocking on cell line recovers more differentially expressed genes",
    subtitle = "Same count filter and BH FDR 5% threshold; pairing removes donor-to-donor baseline variation",
    x = NULL,
    y = "Genes with FDR < 5%"
  ) +
  ylim(0, max(pair_cmp$fdr_5pct) * 1.15) +
  theme_lab()
save_png(p_pair, file.path(fig_dir, "fig13_paired_vs_unpaired.png"), width = 8, height = 5.5)

# ---------------------------------------------------------------------------
# Enrichment: GO over-representation and Hallmark GSEA
# ---------------------------------------------------------------------------
universe <- unique(na.omit(res_tbl$entrez))
up_ids <- unique(na.omit(sig_up$entrez[sig_up$log2FoldChange_shrunk >= 1]))
down_ids <- unique(na.omit(sig_down$entrez[sig_down$log2FoldChange_shrunk <= -1]))

run_go <- function(ids, universe) {
  if (length(ids) < 10) return(NULL)
  enrichGO(
    gene = ids,
    universe = universe,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.10,
    readable = TRUE
  )
}

ego_up <- run_go(up_ids, universe)
ego_down <- run_go(down_ids, universe)

if (!is.null(ego_up) && nrow(as.data.frame(ego_up)) > 0) {
  utils::write.csv(as.data.frame(ego_up), file.path(res_dir, "go_bp_up.csv"), row.names = FALSE)
  p_go_up <- dotplot(ego_up, showCategory = 12) +
    ggtitle("GO biological process: genes induced by dexamethasone") +
    theme_lab(11)
  save_png(p_go_up, file.path(fig_dir, "fig14_go_up.png"), width = 9.5, height = 7)
} else {
  message("No GO BP terms passed the up-regulated ORA thresholds.")
}

if (!is.null(ego_down) && nrow(as.data.frame(ego_down)) > 0) {
  utils::write.csv(as.data.frame(ego_down), file.path(res_dir, "go_bp_down.csv"), row.names = FALSE)
  p_go_down <- dotplot(ego_down, showCategory = 12) +
    ggtitle("GO biological process: genes repressed by dexamethasone") +
    theme_lab(11)
  save_png(p_go_down, file.path(fig_dir, "fig15_go_down.png"), width = 9.5, height = 7)
} else {
  message("No GO BP terms passed the down-regulated ORA thresholds.")
}

# Hallmark GSEA ranked by Wald statistic from the paired model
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
message("Hallmark source: ", hallmark$source)

set.seed(20270101)
fg <- fgsea(pathways = pathways, stats = ranks, minSize = 10, maxSize = 500)
fg <- fg %>% arrange(padj, desc(abs(NES)))
fg_out <- fg %>%
  mutate(leadingEdge = vapply(leadingEdge, function(x) paste(x, collapse = ";"), character(1)))
utils::write.csv(as.data.frame(fg_out), file.path(res_dir, "hallmark_gsea.csv"), row.names = FALSE)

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
      x = "Normalised enrichment score",
      y = NULL,
      fill = NULL
    ) +
    theme_lab(11)
  save_png(p_hall, file.path(fig_dir, "fig16_hallmark_gsea.png"), width = 10, height = max(6, 0.32 * nrow(fg_plot) + 2))
}

# ---------------------------------------------------------------------------
# Headline summary for README / stakeholder note
# ---------------------------------------------------------------------------
crispld2_row <- res_tbl %>% filter(symbol == "CRISPLD2")
top_hall_up <- fg %>% filter(NES > 0) %>% slice_head(n = 3)
top_hall_down <- fg %>% filter(NES < 0) %>% slice_head(n = 3)

summary_lines <- c(
  sprintf("data_source: %s", loaded$source),
  sprintf("n_samples: %d", ncol(counts_raw)),
  sprintf("n_genes_raw: %d", nrow(counts_raw)),
  sprintf("n_genes_filtered: %d", sum(keep)),
  sprintf("library_size_min: %.0f", min(qc$library_size)),
  sprintf("library_size_max: %.0f", max(qc$library_size)),
  sprintf("size_factor_min: %.3f", min(sf$size_factor)),
  sprintf("size_factor_max: %.3f", max(sf$size_factor)),
  sprintf("pca_pc1_percent: %.2f", pct[1]),
  sprintf("pca_pc2_percent: %.2f", pct[2]),
  sprintf("n_tested: %d", n_tested),
  sprintf("n_pvalue_lt_0.05: %d", n_p05),
  sprintf("expected_fp_if_all_null_p05: %.1f", expected_fp_uncorrected),
  sprintf("n_fdr_lt_0.05: %d", n_padj05),
  sprintf("n_fdr_lt_0.01: %d", n_padj01),
  sprintf("n_bonferroni_0.05: %d", n_bonf),
  sprintf("n_fdr05_up: %d", nrow(sig_up)),
  sprintf("n_fdr05_down: %d", nrow(sig_down)),
  sprintf("n_fdr05_abs_shrunk_lfc_ge_1: %d", nrow(sig_lfc1)),
  sprintf("unpaired_fdr_lt_0.05: %d", sum(res_unpaired$padj < 0.05, na.rm = TRUE)),
  sprintf("n_go_up_terms: %d", if (!is.null(ego_up)) nrow(as.data.frame(ego_up)) else 0),
  sprintf("n_go_down_terms: %d", if (!is.null(ego_down)) nrow(as.data.frame(ego_down)) else 0),
  sprintf("n_hallmark_fdr_lt_0.05: %d", sum(fg$padj < 0.05, na.rm = TRUE))
)

if (nrow(crispld2_row) == 1) {
  summary_lines <- c(
    summary_lines,
    sprintf("CRISPLD2_baseMean: %.2f", crispld2_row$baseMean),
    sprintf("CRISPLD2_shrunk_lfc: %.3f", crispld2_row$log2FoldChange_shrunk),
    sprintf("CRISPLD2_lfcSE: %.3f", crispld2_row$lfcSE_shrunk),
    sprintf("CRISPLD2_ci_low: %.3f", crispld2_row$lfc_ci_low),
    sprintf("CRISPLD2_ci_high: %.3f", crispld2_row$lfc_ci_high),
    sprintf("CRISPLD2_pvalue: %.3e", crispld2_row$pvalue),
    sprintf("CRISPLD2_padj: %.3e", crispld2_row$padj)
  )
}

writeLines(summary_lines, file.path(res_dir, "headline_metrics.txt"))
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo.txt"))

message("Analysis complete.")
message(paste(summary_lines, collapse = "\n"))
print(head(sig %>% dplyr::select(symbol, log2FoldChange_shrunk, lfc_ci_low, lfc_ci_high, padj), 10))
if (nrow(fg_plot) > 0) {
  print(fg %>% dplyr::select(pathway, NES, padj) %>% slice_head(n = 8))
}
