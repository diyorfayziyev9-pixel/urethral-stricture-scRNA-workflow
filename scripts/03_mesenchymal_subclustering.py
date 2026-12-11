"""
Step 3. Sub-clustering of the fibroblast compartment
 - separate Schwann/glial cells (SOX10, S100B, MPZ, PLP1) from true fibroblasts
 - fibroblast subtypes; per-sample proportions; scar vs normal comparison
 - pseudobulk DESeq2 on pure fibroblasts
"""
import os, glob
import numpy as np, pandas as pd, scanpy as sc, harmonypy as hm
from scipy import stats
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import matplotlib; matplotlib.use("Agg")

OUT = "results"; RAW = "data/GSE347480/raw"
sc.settings.figdir = OUT; sc.settings.n_jobs = 2
ad = sc.read_h5ad(f"{OUT}/adata_annot.h5ad")
fb = ad[ad.obs.cell_type == "Fibroblast"].copy(); del ad

sc.pp.highly_variable_genes(fb, n_top_genes=2000, flavor="seurat")
t = fb[:, fb.var.highly_variable].copy(); sc.pp.scale(t, max_value=10); sc.tl.pca(t, n_comps=30, random_state=0)
Z = np.asarray(hm.run_harmony(t.obsm["X_pca"], t.obs, "sample", random_state=0).Z_corr)
fb.obsm["X_harm"] = Z.T if Z.shape[0] != fb.n_obs else Z; del t
sc.pp.neighbors(fb, use_rep="X_harm", n_neighbors=20, random_state=0)
sc.tl.leiden(fb, resolution=0.5, random_state=0, flavor="igraph", n_iterations=2, key_added="sub")
sc.tl.umap(fb, random_state=0)

sets = {"Schwann": ["SOX10", "S100B", "MPZ", "PLP1", "CDH19"],
        "Myofibroblast": ["ACTA2", "TAGLN", "POSTN", "CTHRC1"],
        "Matrix_FB": ["COL1A1", "COL3A1", "COL1A2", "FN1"],
        "Universal_FB": ["PI16", "DPT", "CD34", "MFAP5"],
        "Inflammatory_FB": ["CCL19", "CXCL12", "C3", "CFD"]}
sets = {k: [g for g in v if g in fb.var_names] for k, v in sets.items()}
for k, g in sets.items():
    sc.tl.score_genes(fb, g, score_name=k, random_state=0)
sc.pl.dotplot(fb, sets, groupby="sub", standard_scale="var", save="_fibroblast_subclusters.png", show=False)
sc.tl.rank_genes_groups(fb, "sub", method="wilcoxon")
top = pd.DataFrame({c: fb.uns["rank_genes_groups"]["names"][c][:15] for c in fb.obs["sub"].cat.categories})
top.to_csv(f"{OUT}/T5_fibroblast_subcluster_top_markers.csv", index=False)

sch_score = fb.obs.groupby("sub", observed=True)["Schwann"].mean()
schwann_cl = sch_score[sch_score > 0.5].index.tolist()
fb.obs["compartment"] = np.where(fb.obs["sub"].isin(schwann_cl), "Schwann", "Fibroblast")
print("Schwann subclusters:", schwann_cl); print(sch_score.round(2).to_string())

prop = pd.crosstab(fb.obs["sample"], fb.obs["sub"], normalize="index") * 100
prop.round(2).to_csv(f"{OUT}/T6_fibroblast_subcluster_percent.csv")
rows = []
for c in prop.columns:
    s = prop.loc[prop.index.str.startswith("BH"), c]; n = prop.loc[prop.index.str.startswith("ZC"), c]
    rows.append(dict(subcluster=c, scar_mean=s.mean(), normal_mean=n.mean(),
                     log2_ratio=np.log2((s.mean() + 0.1) / (n.mean() + 0.1)), t_p=stats.ttest_ind(s, n).pvalue,
                     top_markers=",".join(top[c][:6])))
pd.DataFrame(rows).round(4).to_csv(f"{OUT}/T7_subcluster_scar_vs_normal.csv", index=False)
print(pd.DataFrame(rows).round(3).to_string())
sc.pl.umap(fb, color=["sub", "group", "Schwann", "Myofibroblast"], wspace=0.35, save="_fibroblast_compartment.png", show=False)
fb.obs[["sample", "group", "sub", "compartment"]].to_csv(f"{OUT}/fibroblast_subcluster_labels.csv")
fb.write_h5ad(f"{OUT}/adata_fibroblast.h5ad", compression="gzip")

# pseudobulk DE on pure fibroblasts (Schwann removed)
keep = fb.obs.index[fb.obs.compartment == "Fibroblast"]
cols = {}
for f in sorted(glob.glob(f"{RAW}/*_barcodes.tsv.gz")):
    pre = os.path.basename(f).split("barcodes")[0]
    a = sc.read_10x_mtx(RAW, prefix=pre, var_names="gene_symbols", cache=False); a.var_names_make_unique()
    smp = "_".join(pre.strip("_").split("_")[1:3]); a.obs_names = [f"{smp}_{b}" for b in a.obs_names]
    ids = a.obs_names.intersection(keep)
    cols[smp] = pd.Series(np.asarray(a[ids].X.sum(axis=0)).ravel(), index=a.var_names)
cnt = pd.DataFrame(cols).fillna(0).astype(int); cnt = cnt.loc[(cnt >= 10).sum(axis=1) >= 3]
md = pd.DataFrame({"group": ["Scar" if c.startswith("BH") else "Normal" for c in cnt.columns]}, index=cnt.columns)
dds = DeseqDataSet(counts=cnt.T, metadata=md, design="~group", quiet=True); dds.deseq2()
st = DeseqStats(dds, contrast=["group", "Scar", "Normal"], quiet=True); st.summary()
res = st.results_df.sort_values("pvalue"); res.to_csv(f"{OUT}/T8_DE_pureFibroblast_pseudobulk.csv")
for thr in [(0.05, 1), (0.1, 0.585)]:
    s = res[(res.padj < thr[0]) & (res.log2FoldChange.abs() > thr[1])]
    print(f"pure FB DEG padj<{thr[0]} |LFC|>{thr[1]}: {len(s)} (up {(s.log2FoldChange>0).sum()})")
print(res.head(30)[["baseMean", "log2FoldChange", "pvalue", "padj"]].round(4).to_string())
