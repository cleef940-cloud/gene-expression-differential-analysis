# Provenance of the CSV exports

These files are a faithful export of the Bioconductor `airway` experiment object, not a re-quantification of the raw reads.

- Experiment: Himes et al., *PLoS ONE* 2014, PMID 24926665
- GEO: GSE52778
- Source object: Bioconductor package `airway` (RangedSummarizedExperiment; 63,677 genes × 8 libraries)
- Export command: `assay(airway, "counts")` and `colData(airway)`, written from R
- Gene annotation: Ensembl IDs from `airway`; symbols and Entrez IDs mapped with `org.Hs.eg.db`

| File | Contents |
| --- | --- |
| `airway_counts.csv` | Gene-level counts. Rows are Ensembl IDs; columns are SRA run IDs. |
| `airway_samples.csv` | Sample table: cell line, dexamethasone status, GEO accession, SRA run. |
| `airway_gene_annotation.csv` | Ensembl, symbol, Entrez ID, and gene biotype. |

The R analysis still loads the Bioconductor package directly. The Python notebook reads these CSVs from the raw GitHub URL of this repository so it can run on Kaggle, where Bioconductor is not available.

License note: the underlying sequencing data are public on GEO. The `airway` package is distributed by Bioconductor. Cite Himes et al. 2014 when reusing the counts.
