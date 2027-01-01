#!/usr/bin/env python3
"""Write the self-contained Python companion notebook."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def md(source: str) -> dict:
    lines = source.strip("\n").split("\n")
    return {
        "cell_type": "markdown",
        "metadata": {},
        "source": [line + "\n" for line in lines[:-1]] + [lines[-1] + "\n"],
    }


def code(source: str) -> dict:
    lines = source.strip("\n").split("\n")
    return {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": [line + "\n" for line in lines[:-1]] + [lines[-1] + "\n"],
    }


cells = [
    md(
        """
# Python companion: paired PyDESeq2 analysis of airway dexamethasone RNA-seq

This notebook is the Kaggle-runnable companion to the R/Bioconductor analysis in `notebooks/analysis.ipynb`. Kaggle no longer runs R notebooks, so this version repeats the same scientific workflow in Python.

**Question.** After 18 hours of 1 µM dexamethasone, which genes change in human airway smooth muscle cells?

**Data.** Gene-level counts from Himes et al., *PLoS ONE* 2014 (GEO [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)), exported from the Bioconductor `airway` package. The notebook reads those CSVs from this repository's raw GitHub URLs.

**Design.** Four cell lines, each untreated and treated. The model is `~ cell + dex`.
"""
    ),
    md("## 1. Install packages\n\nKaggle Python images may already include pandas and matplotlib. PyDESeq2 and gseapy are installed if missing."),
    code(
        """
import importlib
import subprocess
import sys

def ensure(pkg, import_name=None):
    name = import_name or pkg
    try:
        importlib.import_module(name)
    except ImportError:
        subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", pkg])

for pkg, mod in [
    ("pydeseq2", "pydeseq2"),
    ("gseapy", "gseapy"),
    ("pandas", "pandas"),
    ("matplotlib", "matplotlib"),
    ("seaborn", "seaborn"),
    ("scikit-learn", "sklearn"),
]:
    ensure(pkg, mod)

import pydeseq2, gseapy, pandas as pd
print("pydeseq2", pydeseq2.__version__)
print("gseapy", gseapy.__version__)
print("pandas", pd.__version__)
"""
    ),
    md(
        """
## 2. Load the exported airway tables

Primary source: raw GitHub URLs on `main`. If those files are not yet on `main`, the notebook tries this feature branch and then a local `data/` copy.
"""
    ),
    code(
        """
from pathlib import Path
import io
import urllib.request
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA

GITHUB_RAW_CANDIDATES = [
    "https://raw.githubusercontent.com/cleef940-cloud/gene-expression-differential-analysis/main/data",
    "https://raw.githubusercontent.com/cleef940-cloud/gene-expression-differential-analysis/cursor/python-kaggle-companion-6adf/data",
]

def load_csv(filename, **kwargs):
    errors = []
    for base in GITHUB_RAW_CANDIDATES:
        url = f"{base}/{filename}"
        try:
            with urllib.request.urlopen(url, timeout=60) as resp:
                df = pd.read_csv(io.BytesIO(resp.read()), **kwargs)
            return df, url
        except Exception as exc:
            errors.append(f"{url}: {exc}")
    local_candidates = [
        Path("data") / filename,
        Path("../data") / filename,
        Path("/kaggle/working/data") / filename,
    ]
    for path in local_candidates:
        if path.exists():
            return pd.read_csv(path, **kwargs), f"local:{path}"
    raise FileNotFoundError("Could not load " + filename + " from GitHub or local data/. " + " | ".join(errors))

counts_df, counts_src = load_csv("airway_counts.csv")
samples_df, samples_src = load_csv("airway_samples.csv")
annot_df, annot_src = load_csv("airway_gene_annotation.csv")

counts = counts_df.set_index("ensembl")
samples = samples_df.set_index("sample")
annot = annot_df.set_index("ensembl")

print("counts source:", counts_src)
print("samples source:", samples_src)
print("annotation source:", annot_src)
print("counts shape (genes x samples):", counts.shape)
print(samples)
assert list(counts.columns) == list(samples.index)
"""
    ),
    md(
        """
## 3. QC, filtering, and the paired PyDESeq2 model

The same low-count filter as the R analysis is used: keep genes with at least 10 counts in at least 4 samples. PyDESeq2 then estimates median-of-ratios size factors and fits `~ cell + dex`, with untreated as the reference.
"""
    ),
    code(
        """
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

lib = counts.sum(axis=0)
detected = (counts > 0).sum(axis=0)
qc = pd.DataFrame({
    "sample": lib.index,
    "cell": samples.loc[lib.index, "cell"].values,
    "dex": samples.loc[lib.index, "dex"].values,
    "library_size": lib.values,
    "genes_detected": detected.values,
})
print(qc)

fig, ax = plt.subplots(figsize=(8.5, 4.8))
order = qc.sort_values("library_size")
colors = order["dex"].map({"untrt": "#4C78A8", "trt": "#E45756"})
ax.bar(order["sample"], order["library_size"] / 1e6, color=colors)
ax.set_ylabel("Library size (millions of counts)")
ax.set_title("Library sizes for the eight airway RNA-seq samples")
ax.tick_params(axis="x", rotation=45)
fig.tight_layout()
plt.show()

keep = (counts >= 10).sum(axis=1) >= 4
counts_f = counts.loc[keep].copy()
print(f"Genes before filter: {counts.shape[0]}; after filter: {counts_f.shape[0]}")

# PyDESeq2 expects samples x genes
X = counts_f.T
X.index.name = "sample"
meta = samples.loc[X.index, ["cell", "dex"]].copy()
meta["cell"] = meta["cell"].astype("category")
meta["dex"] = pd.Categorical(meta["dex"], categories=["untrt", "trt"])

dds = DeseqDataSet(
    counts=X.astype(int),
    metadata=meta,
    design="~cell + dex",
    refit_cooks=True,
    n_cpus=2,
    quiet=False,
)
dds.deseq2()
print("Design matrix columns:", list(dds.obsm["design_matrix"].columns))
print("Size factors:")
print(pd.Series(dds.obs["size_factors"], name="size_factor"))
"""
    ),
    md(
        """
## 4. VST and PCA

PyDESeq2's variance-stabilising transform is applied without using the design (`use_design=False`), matching the blind VST used for QC in the R notebook. PCA is then run on the VST matrix.
"""
    ),
    code(
        """
dds.vst(use_design=False)
vst = pd.DataFrame(dds.layers["vst_counts"], index=dds.obs_names, columns=dds.var_names)

pca = PCA(n_components=2, random_state=20270101)
coords = pca.fit_transform(vst.values)
pca_df = pd.DataFrame(coords, columns=["PC1", "PC2"], index=vst.index)
pca_df["cell"] = meta.loc[pca_df.index, "cell"].astype(str)
pca_df["dex"] = meta.loc[pca_df.index, "dex"].astype(str)
var = 100 * pca.explained_variance_ratio_
print(pca_df)
print(f"PC1 {var[0]:.2f}% ; PC2 {var[1]:.2f}%")

fig, ax = plt.subplots(figsize=(7.5, 5.5))
palette = {"untrt": "#4C78A8", "trt": "#E45756"}
markers = {"N61311": "P", "N052611": "o", "N080611": "s", "N061011": "^"}
for _, row in pca_df.iterrows():
    ax.scatter(row["PC1"], row["PC2"], c=palette[row["dex"]], marker=markers[row["cell"]], s=90)
    ax.text(row["PC1"] + 0.6, row["PC2"] + 0.6, row["cell"], fontsize=8)
ax.set_xlabel(f"PC1 ({var[0]:.1f}%)")
ax.set_ylabel(f"PC2 ({var[1]:.1f}%)")
ax.set_title("PCA of PyDESeq2 VST counts")
fig.tight_layout()
plt.show()
"""
    ),
    md(
        """
## 5. Wald test, BH FDR, and LFC shrinkage

PyDESeq2 applies Benjamini-Hochberg adjustment and, when available, apeGLM shrinkage. Unshrunk MLE fold changes are stored before shrinkage because `lfc_shrink()` overwrites the fold-change column.
"""
    ),
    code(
        """
ds = DeseqStats(dds, contrast=["dex", "trt", "untrt"], alpha=0.05, quiet=False)
ds.summary()
res = ds.results_df.copy()
res["log2FoldChange_mle"] = res["log2FoldChange"]
res["lfcSE_mle"] = res["lfcSE"]

shrunk = False
try:
    ds.lfc_shrink(coeff="dex[T.trt]")
    shrunk = bool(getattr(ds, "shrunk_LFCs", True))
    res["log2FoldChange_shrunk"] = ds.results_df["log2FoldChange"]
    res["lfcSE_shrunk"] = ds.results_df["lfcSE"]
except Exception as exc:
    print("LFC shrinkage failed; using MLE fold changes.", exc)
    res["log2FoldChange_shrunk"] = res["log2FoldChange_mle"]
    res["lfcSE_shrunk"] = res["lfcSE_mle"]

res = res.join(annot, how="left")
res["symbol"] = res["symbol"].fillna(res.index.to_series())
n_tested = int(res["pvalue"].notna().sum())
n_p05 = int((res["pvalue"] < 0.05).sum())
n_fdr05 = int((res["padj"] < 0.05).sum())
n_up = int(((res["padj"] < 0.05) & (res["log2FoldChange_shrunk"] > 0)).sum())
n_down = int(((res["padj"] < 0.05) & (res["log2FoldChange_shrunk"] < 0)).sum())
print(f"Shrinkage applied: {shrunk}")
print(f"Genes tested: {n_tested}")
print(f"Raw p < 0.05: {n_p05}")
print(f"Expected false positives if all genes were null at p < 0.05: {0.05 * n_tested:.0f}")
print(f"BH FDR < 0.05: {n_fdr05} (up {n_up}, down {n_down})")

sig = res.loc[res["padj"] < 0.05].sort_values(["padj", "log2FoldChange_shrunk"], ascending=[True, False])
print(sig[["symbol", "baseMean", "log2FoldChange_shrunk", "lfcSE_shrunk", "padj"]].head(12))

if "CRISPLD2" in set(res["symbol"]):
    row = res.loc[res["symbol"] == "CRISPLD2"].iloc[0]
    ci_low = row["log2FoldChange_shrunk"] - 1.96 * row["lfcSE_shrunk"]
    ci_high = row["log2FoldChange_shrunk"] + 1.96 * row["lfcSE_shrunk"]
    print(
        f"CRISPLD2 shrunk LFC {row['log2FoldChange_shrunk']:.3f} "
        f"(approx 95% CI {ci_low:.3f} to {ci_high:.3f}), padj {row['padj']:.3e}"
    )
"""
    ),
    md("## 6. MA plot, volcano plot, and top-gene heatmap"),
    code(
        """
plot_df = res.dropna(subset=["pvalue", "log2FoldChange_shrunk"]).copy()
plot_df["significant"] = plot_df["padj"] < 0.05

fig, ax = plt.subplots(figsize=(7.5, 5.5))
ax.scatter(plot_df.loc[~plot_df["significant"], "baseMean"],
           plot_df.loc[~plot_df["significant"], "log2FoldChange_shrunk"],
           s=8, c="#BDBDBD", alpha=0.5, label="FDR >= 5%")
ax.scatter(plot_df.loc[plot_df["significant"], "baseMean"],
           plot_df.loc[plot_df["significant"], "log2FoldChange_shrunk"],
           s=8, c="#E45756", alpha=0.5, label="FDR < 5%")
ax.set_xscale("log")
ax.axhline(0, color="black", linewidth=0.6)
ax.set_xlabel("Mean of normalised counts")
ax.set_ylabel("Shrunken log2 fold change")
ax.set_title("MA plot (PyDESeq2, apeGLM shrinkage)")
ax.legend(frameon=False)
fig.tight_layout()
plt.show()

fig, ax = plt.subplots(figsize=(7.8, 5.8))
ax.scatter(plot_df.loc[~plot_df["significant"], "log2FoldChange_shrunk"],
           -np.log10(plot_df.loc[~plot_df["significant"], "pvalue"].clip(lower=1e-300)),
           s=8, c="#BDBDBD", alpha=0.5, label="FDR >= 5%")
ax.scatter(plot_df.loc[plot_df["significant"], "log2FoldChange_shrunk"],
           -np.log10(plot_df.loc[plot_df["significant"], "pvalue"].clip(lower=1e-300)),
           s=8, c="#E45756", alpha=0.5, label="FDR < 5%")
label_df = sig.head(10)
if "CRISPLD2" in set(res["symbol"]):
    label_df = pd.concat([label_df, res.loc[res["symbol"] == "CRISPLD2"]]).drop_duplicates()
for gene, row in label_df.iterrows():
    ax.text(row["log2FoldChange_shrunk"], -np.log10(max(row["pvalue"], 1e-300)),
            str(row["symbol"]), fontsize=8)
ax.axvline(-1, color="grey", linestyle="--", linewidth=0.6)
ax.axvline(1, color="grey", linestyle="--", linewidth=0.6)
ax.set_xlabel("Shrunken log2 fold change")
ax.set_ylabel("-log10 raw p-value")
ax.set_title("Volcano plot: dexamethasone versus untreated")
ax.legend(frameon=False)
fig.tight_layout()
plt.show()

top = sig.head(30)
mat = vst[top.index].T
mat.index = top["symbol"].values
mat = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1).replace(0, np.nan), axis=0)
col_colors = meta.loc[mat.columns, "dex"].map({"untrt": "#4C78A8", "trt": "#E45756"})
g = sns.clustermap(
    mat.fillna(0),
    cmap="RdBu_r",
    col_colors=col_colors,
    figsize=(8.5, 9),
    yticklabels=True,
    xticklabels=True,
)
g.fig.suptitle("Top 30 genes by BH-adjusted p-value (row-scaled VST)", y=1.02)
plt.show()
"""
    ),
    md(
        """
## 7. Hallmark enrichment with gseapy

Genes are ranked by the Wald statistic. Hallmark sets are read from the committed MSigDB GMT (Entrez IDs). This is a preranked GSEA, analogous to the R `fgsea` step.
"""
    ),
    code(
        """
import gseapy as gp

def load_gmt(filename="h.all.entrez.gmt"):
    text = None
    source = None
    for base in GITHUB_RAW_CANDIDATES:
        url = f"{base}/{filename}"
        try:
            with urllib.request.urlopen(url, timeout=60) as resp:
                text = resp.read().decode("utf-8")
            source = url
            break
        except Exception:
            continue
    if text is None:
        for path in [Path("data") / filename, Path("../data") / filename]:
            if path.exists():
                text = path.read_text()
                source = f"local:{path}"
                break
    if text is None:
        broad = "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs/h.all.v2025.1.Hs.entrez.gmt"
        with urllib.request.urlopen(broad, timeout=60) as resp:
            text = resp.read().decode("utf-8")
        source = broad
    pathways = {}
    for line in text.splitlines():
        parts = line.strip().split("\\t")
        if len(parts) >= 3:
            pathways[parts[0]] = parts[2:]
    return pathways, source

pathways, gmt_src = load_gmt()
print("Hallmark source:", gmt_src, "n sets:", len(pathways))

rank = res.dropna(subset=["stat", "entrez"]).copy()
rank["entrez"] = rank["entrez"].astype(str).str.replace(r"\\.0$", "", regex=True)
rank = rank.loc[rank["entrez"].str.match(r"^[0-9]+$")]
rank = rank.sort_values("stat", key=lambda s: s.abs(), ascending=False).drop_duplicates("entrez")
rnk = rank.set_index("entrez")["stat"].sort_values(ascending=False)
print(" ranked genes:", rnk.shape[0])

pre = gp.prerank(
    rnk=rnk,
    gene_sets=pathways,
    min_size=10,
    max_size=500,
    permutation_num=1000,
    seed=20270101,
    outdir=None,
    no_plot=True,
    verbose=False,
)
gsea_tbl = pre.res2d.copy()
# Column names differ slightly across gseapy versions
fdr_col = "FDR q-val" if "FDR q-val" in gsea_tbl.columns else "fdr"
nes_col = "NES" if "NES" in gsea_tbl.columns else "nes"
term_col = "Term" if "Term" in gsea_tbl.columns else gsea_tbl.columns[0]
gsea_tbl[fdr_col] = pd.to_numeric(gsea_tbl[fdr_col], errors="coerce")
gsea_tbl[nes_col] = pd.to_numeric(gsea_tbl[nes_col], errors="coerce")
sig_sets = gsea_tbl.loc[gsea_tbl[fdr_col] < 0.05].sort_values(nes_col)
print(f"Hallmark sets with FDR < 5%: {len(sig_sets)}")
print(sig_sets[[term_col, nes_col, fdr_col]].to_string(index=False))

if len(sig_sets) > 0:
    fig, ax = plt.subplots(figsize=(9, max(4.5, 0.32 * len(sig_sets) + 1.5)))
    colors = ["#E45756" if v > 0 else "#4C78A8" for v in sig_sets[nes_col]]
    labels = sig_sets[term_col].str.replace("^HALLMARK_", "", regex=True).str.replace("_", " ")
    ax.barh(labels, sig_sets[nes_col], color=colors)
    ax.axvline(0, color="black", linewidth=0.6)
    ax.set_xlabel("Normalised enrichment score")
    ax.set_title("MSigDB Hallmark GSEA (gseapy prerank)")
    fig.tight_layout()
    plt.show()
"""
    ),
    md(
        """
## 8. Comparison with the R/DESeq2 result

The R analysis is the reference implementation. PyDESeq2 follows the same model, but the two codebases are not bit-identical: dispersion fitting, Cook's filtering, independent filtering, and numerical tolerances can move a few hundred borderline genes across the FDR threshold.
"""
    ),
    code(
        """
r_urls = [
    "https://raw.githubusercontent.com/cleef940-cloud/gene-expression-differential-analysis/main/results/deseq2_results_paired.csv",
    "https://raw.githubusercontent.com/cleef940-cloud/gene-expression-differential-analysis/cursor/python-kaggle-companion-6adf/results/deseq2_results_paired.csv",
]
r_res = None
r_src = None
for r_url in r_urls:
    try:
        r_res = pd.read_csv(r_url)
        r_src = r_url
        break
    except Exception:
        continue
if r_res is None:
    for path in [Path("results/deseq2_results_paired.csv"), Path("../results/deseq2_results_paired.csv")]:
        if path.exists():
            r_res = pd.read_csv(path)
            r_src = f"local:{path}"
            break
if r_res is None:
    raise FileNotFoundError("Could not load the R DESeq2 results table for comparison.")

print("R results source:", r_src)
r_sig = set(r_res.loc[r_res["padj"] < 0.05, "ensembl"])
py_sig = set(res.index[res["padj"] < 0.05])
overlap = r_sig & py_sig
print(f"R FDR < 5%: {len(r_sig)}")
print(f"Python FDR < 5%: {len(py_sig)}")
print(f"Overlap: {len(overlap)}")
print(f"R only: {len(r_sig - py_sig)}")
print(f"Python only: {len(py_sig - r_sig)}")
print(f"Jaccard: {len(overlap) / len(r_sig | py_sig):.3f}")

merged = (
    r_res[["ensembl", "padj", "log2FoldChange", "stat"]]
    .rename(columns={"padj": "padj_r", "log2FoldChange": "lfc_r", "stat": "stat_r"})
    .merge(
        res.reset_index()[["ensembl", "padj", "log2FoldChange_mle", "stat"]].rename(
            columns={"padj": "padj_py", "log2FoldChange_mle": "lfc_py", "stat": "stat_py"}
        ),
        on="ensembl",
        how="inner",
    )
)
ok = merged.dropna(subset=["stat_r", "stat_py"])
print(f"Wald statistic correlation: {ok['stat_r'].corr(ok['stat_py']):.4f}")
print(f"MLE LFC correlation: {merged.dropna(subset=['lfc_r','lfc_py'])['lfc_r'].corr(merged.dropna(subset=['lfc_r','lfc_py'])['lfc_py']):.4f}")

fig, ax = plt.subplots(figsize=(5.8, 5.5))
ax.scatter(ok["stat_r"], ok["stat_py"], s=6, alpha=0.25, c="#4C78A8")
lims = [min(ok["stat_r"].min(), ok["stat_py"].min()), max(ok["stat_r"].max(), ok["stat_py"].max())]
ax.plot(lims, lims, color="grey", linewidth=0.8)
ax.set_xlabel("R DESeq2 Wald statistic")
ax.set_ylabel("PyDESeq2 Wald statistic")
ax.set_title("Gene-level Wald statistics agree closely")
fig.tight_layout()
plt.show()

print(
    "Differences are expected: PyDESeq2 reimplements DESeq2 in Python, "
    "and independent filtering / Cook's handling can change which borderline genes receive an adjusted p-value."
)
"""
    ),
    md(
        """
## 9. Notes for a research team

- The R/DESeq2 notebook remains the primary analysis. This Python notebook is the Kaggle-executable companion.
- Counts are the public GSE52778 matrix exported from Bioconductor `airway`, not a new alignment.
- BH FDR still matters: thousands of tests at raw p < 0.05 would produce hundreds of false leads if every gene were null.
- Four in-vitro donor lines cannot support a clinical claim about inhaled corticosteroids.
"""
    ),
]

nb = {
    "nbformat": 4,
    "nbformat_minor": 5,
    "metadata": {
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python", "pygments_lexer": "ipython3"},
    },
    "cells": cells,
}

out = ROOT / "notebooks" / "analysis_python.ipynb"
out.write_text(json.dumps(nb, indent=1))
print(f"Wrote {out} with {len(cells)} cells")
