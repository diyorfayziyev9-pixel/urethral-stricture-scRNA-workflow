"""
Step 1. GSE347480 (human urethral scar vs normal urethra, scRNA-seq)
QC -> normalisation -> HVG -> PCA -> Harmony (by sample) -> Leiden -> UMAP -> marker-based annotation
Output: ~/results/adata_annot.h5ad, QC table, marker dotplot, UMAPs
"""
import os, glob, gc
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
import harmonypy as hm
import matplotlib; matplotlib.use("Agg")

RAW = "data/GSE347480/raw"
OUT = "results"; os.makedirs(OUT, exist_ok=True)
sc.settings.figdir = OUT
sc.settings.verbosity = 1
sc.settings.n_jobs = 2

samples = sorted({os.path.basename(f).split("_barcodes")[0] for f in glob.glob(f"{RAW}/*_barcodes.tsv.gz")})
adatas, qc_rows = [], []
for s in samples:
    gsm, grp, rep = s.split("_")
    a = sc.read_10x_mtx(RAW, prefix=f"{s}_", var_names="gene_symbols", cache=False)
    a.var_names_make_unique()
    a.obs["sample"] = f"{grp}_{rep}"
    a.obs["group"] = "Scar" if grp == "BH" else "Normal"
    a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    n0 = a.n_obs
    a = a[(a.obs.n_genes_by_counts >= 200) & (a.obs.n_genes_by_counts <= 6000) &
          (a.obs.pct_counts_mt < 20)].copy()
    qc_rows.append(dict(sample=a.obs["sample"].iloc[0], group=a.obs["group"].iloc[0],
                        cells_raw=n0, cells_qc=a.n_obs,
                        median_genes=int(a.obs.n_genes_by_counts.median()),
                        median_umi=int(a.obs.total_counts.median())))
    a.obs_names = [f"{a.obs['sample'].iloc[0]}_{bc}" for bc in a.obs_names]
    sc.pp.scrublet(a, random_state=0)
    a = a[~a.obs["predicted_doublet"].astype(bool)].copy()
    qc_rows[-1]["cells_after_doublet_removal"] = a.n_obs
    a.X = a.X.astype(np.float32)
    adatas.append(a); gc.collect()
    print(qc_rows[-1])

adata = sc.concat(adatas, join="inner"); del adatas; gc.collect()
pd.DataFrame(qc_rows).to_csv(f"{OUT}/T1_qc_per_sample.csv", index=False)
sc.pp.filter_genes(adata, min_cells=10)


# raw counts are re-read from GEO files for pseudobulk (memory limit)
sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2500, flavor="seurat")
ad = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(ad, max_value=10); sc.tl.pca(ad, n_comps=40, random_state=0)
ho = hm.run_harmony(ad.obsm["X_pca"], ad.obs, "sample", random_state=0)
Z = np.asarray(ho.Z_corr)
adata.obsm["X_pca_harmony"] = Z.T if Z.shape[0] != adata.n_obs else Z
del ad; gc.collect()
sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=20, random_state=0)
sc.tl.leiden(adata, resolution=0.6, random_state=0, flavor="igraph", n_iterations=2)
sc.tl.umap(adata, random_state=0)

markers = {
    "Fibroblast": ["DCN", "LUM", "COL1A1", "PDGFRA"],
    "SMC-Pericyte": ["ACTA2", "MYH11", "DES", "RGS5"],
    "Endothelial": ["PECAM1", "VWF", "CDH5"],
    "Epithelial": ["KRT5", "KRT13", "UPK1B", "EPCAM"],
    "Macrophage": ["CD68", "CD163", "LYZ", "C1QA"],
    "T-NK": ["CD3D", "CD3E", "NKG7"],
    "B-Plasma": ["MS4A1", "CD79A", "JCHAIN"],
    "Mast": ["TPSAB1", "CPA3", "KIT"],
}
mk = {k: [g for g in v if g in adata.var_names] for k, v in markers.items()}
sc.pl.dotplot(adata, mk, groupby="leiden", use_raw=False, standard_scale="var", save="_markers_by_cluster.png", show=False)

# automatic annotation: cluster -> cell type with the highest mean marker score
for ct, g in mk.items():
    sc.tl.score_genes(adata, g, score_name=f"sc_{ct}", use_raw=False, random_state=0)
score_cols = [f"sc_{c}" for c in mk]
cl_scores = adata.obs.groupby("leiden", observed=True)[score_cols].mean()
cl2ct = cl_scores.idxmax(axis=1).str.replace("sc_", "", regex=False).to_dict()
adata.obs["cell_type"] = adata.obs["leiden"].map(cl2ct).astype("category")
cl_scores.assign(assigned=cl_scores.idxmax(axis=1)).to_csv(f"{OUT}/T2_cluster_annotation_scores.csv")

sc.pl.umap(adata, color=["cell_type", "group", "sample"], use_raw=False, wspace=0.4, save="_overview.png", show=False)
sc.pl.dotplot(adata, mk, groupby="cell_type", use_raw=False, standard_scale="var", save="_markers_by_celltype.png", show=False)

comp = pd.crosstab(adata.obs["sample"], adata.obs["cell_type"], normalize="index") * 100
comp.round(2).to_csv(f"{OUT}/T3_celltype_composition_percent.csv")
adata.X = adata.X.astype(np.float32)
adata.write_h5ad(f"{OUT}/adata_annot.h5ad", compression="gzip")
print(comp.round(1)); print("cells:", adata.n_obs)
