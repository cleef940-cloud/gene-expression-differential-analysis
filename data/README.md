# Data

The analysis uses the public `airway` RNA-seq experiment:

- Study: Himes et al., *PLoS ONE* 2014, [PMID 24926665](https://pubmed.ncbi.nlm.nih.gov/24926665/)
- GEO: [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)
- Convenient Bioconductor object: [airway](https://bioconductor.org/packages/airway)

The R notebook loads the count matrix from the Bioconductor `airway` package. A compact RDS copy is stored here for offline inspection. The original sequencing files remain on GEO.

CSV exports for the Python / Kaggle companion:

- `airway_counts.csv` — gene-level counts
- `airway_samples.csv` — cell line and dexamethasone status
- `airway_gene_annotation.csv` — Ensembl, symbol, Entrez ID

See `PROVENANCE.md` for the export source. No Kaggle dataset attachment is used.
