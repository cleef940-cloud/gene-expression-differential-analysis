# Data

The analysis uses the public `airway` RNA-seq experiment:

- Study: Himes et al., *PLoS ONE* 2014, [PMID 24926665](https://pubmed.ncbi.nlm.nih.gov/24926665/)
- GEO: [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)
- Convenient Bioconductor object: [airway](https://bioconductor.org/packages/airway)

The notebook loads the count matrix from the Bioconductor `airway` package. A compact RDS copy may be written here after the first successful run so the repository can be inspected offline. The original sequencing files remain on GEO.

Optional Kaggle attachment with the same experiment: [RNA-seq Airway Data](https://www.kaggle.com/datasets/usharengaraju/indian-women-in-defense) (`airway_scaledcounts.csv`, `airway_metadata.csv`). The notebook does not require that attachment.
