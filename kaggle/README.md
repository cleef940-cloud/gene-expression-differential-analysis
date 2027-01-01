# Kaggle notebook

Kaggle no longer runs R notebooks ([announcement](https://www.kaggle.com/discussions/product-announcements/751525)). The Kaggle deliverable is the Python companion.

1. Replace `KAGGLE_USERNAME` in `kernel-metadata.json` with your Kaggle username.
2. Enable internet. The notebook installs PyDESeq2 and gseapy if needed, and reads the airway CSVs from this repository's raw GitHub URLs.
3. Do not attach a Kaggle dataset.
4. Push with `kaggle kernels push -p kaggle`.

`analysis_python.ipynb` in this folder is the same executed notebook as `notebooks/analysis_python.ipynb`.
`dataset_sources` is empty on purpose.
The R notebook remains in `notebooks/analysis.ipynb` for local use.
