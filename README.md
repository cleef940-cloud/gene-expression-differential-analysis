# Dexamethasone response in airway smooth muscle: paired DESeq2 analysis

Glucocorticoids such as dexamethasone are first-line anti-inflammatory drugs in asthma, and airway smooth muscle is one of their target tissues. This project asks a concrete preclinical question: after 18 hours of 1 µM dexamethasone, which genes and pathways change in human airway smooth muscle cells, and how strong is the statistical evidence? The analysis is written for a biotech research team that needs QC, a paired model, FDR control, effect-size uncertainty, and pathway context rather than a gene list alone.

## Dataset

- Study: Himes BE et al. RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. *PLoS ONE*. 2014;9(6):e99625. [PMID 24926665](https://pubmed.ncbi.nlm.nih.gov/24926665/)
- GEO: [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)
- Analysis object: Bioconductor package [`airway`](https://bioconductor.org/packages/airway) (gene-level counts for the four dexamethasone / untreated pairs)
- Design: four primary human airway smooth muscle cell lines (N61311, N052611, N080611, N061011), each sequenced untreated and after dexamethasone. 63,677 Ensembl genes × 8 libraries.

The notebook loads counts from the `airway` package. A compact RDS copy is stored in `data/` for offline inspection (5.5 MB). Optional Kaggle attachment with the same experiment: [RNA-seq Airway Data](https://www.kaggle.com/datasets/usharengaraju/indian-women-in-defense). Internet must be on if that attachment is not used, because the notebook installs Bioconductor packages and can download the Hallmark GMT.

## Methods

1. QC of library size and gene detection.
2. Filter: keep genes with ≥10 counts in ≥4 samples (16,139 genes).
3. DESeq2 median-of-ratios size factors.
4. Blind variance-stabilising transform; mean-SD diagnostic; PCA and sample clustering.
5. Paired negative-binomial model `~ cell + dex`, Wald test, untreated as reference.
6. Benjamini-Hochberg FDR at 5%. Unpaired `~ dex` model as a sensitivity check.
7. apeglm log-fold-change shrinkage; approximate 95% Wald intervals from the shrunken SE.
8. GO biological-process over-representation for induced and repressed genes with |shrunken LFC| ≥ 1.
9. MSigDB Hallmark GSEA ranked by the paired Wald statistic.

Multiple testing matters because 16,139 gene-wise tests at raw p < 0.05 would produce about 807 false positives if every gene were null. BH controls the expected false discovery rate among the genes declared significant.

## Key results

Numbers below are from the committed run.

- Library sizes range from 15.2 to 30.8 million counts. Size factors range from 0.67 to 1.40. No library was dropped.
- PCA on VST counts: PC1 explains 39.9% of variance and separates treatment; PC2 explains 23.3% and offsets cell line N080611. Samples cluster by treatment.
- Paired model: 5,488 genes have raw p < 0.05; **4,081 genes have BH FDR < 5%** (2,190 up, 1,891 down). 2,934 genes pass FDR < 1%. Bonferroni 5% retains 1,459 genes. 760 genes have FDR < 5% and |shrunken LFC| ≥ 1.
- Ignoring pairing (`~ dex`) yields 2,773 genes at FDR < 5%. Blocking on cell line is the appropriate analysis and recovers more discoveries.
- `CRISPLD2`, the gene highlighted by Himes et al., is induced: shrunken log2 fold change **2.60** (approximate 95% CI **2.24 to 2.96**), FDR 1.6×10⁻⁴⁵. Other canonical glucocorticoid targets include `DUSP1` (LFC 2.94), `KLF15` (LFC 4.43), `PER1` (LFC 3.17), and `FKBP5` (LFC 3.97).
- Strongest FDR hits include `SPARCL1` (shrunken LFC 4.56, 95% CI 4.19 to 4.92).
- GO: induced genes enrich for response to hormone / glucocorticoid stimulus and extracellular-matrix organisation. Repressed genes enrich for circulatory-system and cell-migration terms; those labels need gene-level review because GO membership is overlapping and not airway-specific.
- Hallmark GSEA: 18 sets at FDR < 5%. Strongest positive NES is adipogenesis (NES 1.94, FDR 1.6×10⁻⁵). Interferon-alpha response and p53 pathway are among the repressed sets. The TNF/NF-κB Hallmark set has positive NES; its leading edge includes glucocorticoid-induced feedback genes such as `DUSP1`, `NFKBIA`, and `TNFAIP3`, so the set label should not be read as “TNF cytokine increased.”

![PCA of VST counts](figures/fig06_pca.png)

![Volcano plot](figures/fig10_volcano.png)

![Top-gene heatmap](figures/fig12_heatmap_top_genes.png)

![Hallmark GSEA](figures/fig16_hallmark_gsea.png)

## Limitations and assumptions checked

- Mean-SD plot: VST flattens the mean-variance trend used by PCA.
- Dispersion plot: gene-wise estimates shrink toward a decreasing mean-dispersion trend.
- p-value histogram: peak near zero on a fairly flat background, consistent with a mixture of DE and null genes.
- Cook's distances: a few genes have large maximum Cook's D; DESeq2's default outlier handling was left in place.
- BH FDR assumes independence or positive dependence. Gene-gene correlation can move the realised FDR away from 5%.
- Four male donor lines, in-vitro 18 h treatment, gene-level counts only. Results do not estimate clinical steroid response.
- Approximate fold-change intervals are Wald intervals from apeglm standard errors, not a second cohort.

## Reproduce

```bash
# R >= 4.3 with Bioconductor
Rscript R/install_packages.R
Rscript R/run_analysis.R
# or
make install && make analysis
```

The executed notebook is `notebooks/analysis.ipynb`. On Kaggle, upload that notebook, enable internet, and run top to bottom. `kaggle/kernel-metadata.json` is the API metadata (`KAGGLE_USERNAME` is a placeholder). After execution, copy the notebook into `kaggle/` if you push with `kaggle kernels push -p kaggle`.

Outputs: `figures/` (PNG), `results/` (CSV and headline metrics), `data/airway_se.rds`.

## Skills demonstrated

- RNA-seq QC, count filtering, and DESeq2 median-of-ratios normalisation
- Variance-stabilising transform, PCA, and sample clustering
- Paired experimental design in a negative-binomial GLM
- Benjamini-Hochberg FDR control and interpretation of uncorrected p-values
- apeglm fold-change shrinkage and Wald confidence intervals
- MA / volcano plots and top-gene heatmaps
- GO over-representation and Hallmark GSEA with explicit caveats
- Reproducible R/Bioconductor workflow that also runs on Kaggle
