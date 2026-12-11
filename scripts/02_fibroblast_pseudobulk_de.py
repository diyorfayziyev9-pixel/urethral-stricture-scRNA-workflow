"""
Step 2. Fibroblast scar-vs-normal differential expression
 - pseudobulk (sum of raw counts per sample) + DESeq2 (pydeseq2), 3 scar vs 3 normal
 - same for macrophages (secondary)
Output: T4_DE_<celltype>_pseudobulk.csv, volcano plot
"""
import os, glob
import numpy as np, pandas as pd, scanpy as sc, anndata as an
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

RAW = "data/GSE347480/raw"; OUT = "results"
meta = sc.read_h5ad(f"{OUT}/adata_annot.h5ad", backed="r").obs[["sample", "group", "cell_type"]].copy()

def pseudobulk(cell_type):
    cols, names = [], []
    for f in sorted(glob.glob(f"{RAW}/*_barcodes.tsv.gz")):
        pre = os.path.basename(f).split("barcodes")[0]
        a = sc.read_10x_mtx(RAW, prefix=pre, var_names="gene_symbols", cache=False)
        a.var_names_make_unique()
        smp = "_".join(pre.strip("_").split("_")[1:3])
        a.obs_names = [f"{smp}_{b}" for b in a.obs_names]
        ids = meta.index[(meta["sample"] == smp) & (meta["cell_type"] == cell_type)]
        ids = a.obs_names.intersection(ids)
        cols.append(pd.Series(np.asarray(a[ids].X.sum(axis=0)).ravel(), index=a.var_names))
        names.append((smp, len(ids)))
    cnt = pd.concat(cols, axis=1).fillna(0).astype(int); cnt.columns = [n for n, _ in names]
    return cnt, dict(names)

for ct in ["Fibroblast", "Macrophage"]:
    cnt, ncell = pseudobulk(ct)
    cnt = cnt.loc[(cnt >= 10).sum(axis=1) >= 3]
    md = pd.DataFrame({"group": ["Scar" if c.startswith("BH") else "Normal" for c in cnt.columns]}, index=cnt.columns)
    dds = DeseqDataSet(counts=cnt.T, metadata=md, design="~group", refit_cooks=True, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["group", "Scar", "Normal"], quiet=True); st.summary()
    res = st.results_df.sort_values("pvalue")
    res.to_csv(f"{OUT}/T4_DE_{ct}_pseudobulk.csv")
    sig = res[(res.padj < 0.05) & (res.log2FoldChange.abs() > 1)]
    print(ct, "cells/sample:", ncell, "| genes tested:", len(res),
          "| DEG padj<0.05 & |log2FC|>1:", len(sig), "(up", (sig.log2FoldChange > 0).sum(), ", down", (sig.log2FoldChange < 0).sum(), ")")
    print(sig.head(25)[["baseMean", "log2FoldChange", "padj"]].round(4).to_string())
    fig, ax = plt.subplots(figsize=(5, 4.5))
    r = res.dropna(subset=["padj"])
    c = np.where((r.padj < 0.05) & (r.log2FoldChange > 1), "#c0392b", np.where((r.padj < 0.05) & (r.log2FoldChange < -1), "#2e86c1", "#bbbbbb"))
    ax.scatter(r.log2FoldChange, -np.log10(r.padj), s=4, c=c, linewidths=0)
    for g in sig.head(12).index:
        ax.annotate(g, (r.loc[g, "log2FoldChange"], -np.log10(r.loc[g, "padj"])), fontsize=7)
    ax.set_xlabel("log2 fold change (scar vs normal)"); ax.set_ylabel("-log10 adjusted p")
    ax.set_title(f"{ct}: pseudobulk DESeq2 (3 vs 3)")
    fig.tight_layout(); fig.savefig(f"{OUT}/F_volcano_{ct}.png", dpi=200); plt.close(fig)
