# Kaggle notebook

1. Replace `KAGGLE_USERNAME` in `kernel-metadata.json` with your Kaggle username.
2. Enable internet so the notebook can install Bioconductor packages, including `airway`, and download the Hallmark GMT.
3. Do not attach a Kaggle dataset. The notebook loads counts from Bioconductor `airway` (GEO GSE52778).
4. Push with `kaggle kernels push -p kaggle`.

`analysis.ipynb` in this folder is the same executed notebook as `notebooks/analysis.ipynb`.
`dataset_sources` in `kernel-metadata.json` is empty on purpose.
