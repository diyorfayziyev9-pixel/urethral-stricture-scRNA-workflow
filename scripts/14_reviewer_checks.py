"""
Step 14. Reviewer-driven robustness checks
 (a) composition vs expression: LOX/SFRP2/THBS1 scar vs normal WITHIN each fibroblast subcluster (per patient means)
 (b) leave-one-patient-out paired DESeq2: p and padj for candidate genes
 (c) hypoxia specificity: PROGENy hypoxia (single-cell ULM) per cell type, scar - normal, per patient
     (if hypoxia rises in every cell type, ex vivo ischaemia/handling is a likely confounder)
"""
import os, glob, numpy as np, pandas as pd, scanpy as sc, decoupler as dc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
OUT = "results"; rng = np.random.default_rng(0)
genes = ["LOX", "SFRP2", "THBS1", "SERPINE1", "APOE", "C3", "PTGDS"]

# (a) within-subcluster
fb = sc.read_h5ad(f"{OUT}/adata_fibroblast.h5ad")
fb = fb[fb.obs.compartment == "Fibroblast"]
X = pd.DataFrame(np.asarray(fb[:, genes].X.todense()), columns=genes, index=fb.obs_names)
X["sample"] = fb.obs["sample"].values; X["sub"] = fb.obs["sub"].astype(str).values
rows = []
for s in sorted(X["sub"].unique(), key=int):
    sub = X[X["sub"] == s]
    n = sub.groupby("sample").size()
    if (n.reindex([f"{g}_{i}" for g in ("BH", "ZC") for i in (1, 2, 3)]).fillna(0) < 20).any():
        continue
    m = sub.groupby("sample")[genes].mean()
    for g in genes:
        diffs = [m.loc[f"BH_{i}", g] - m.loc[f"ZC_{i}", g] for i in (1, 2, 3)]
        rows.append(dict(subcluster=s, gene=g, diff_P1=diffs[0], diff_P2=diffs[1], diff_P3=diffs[2],
                         up_in_all3=all(d > 0 for d in diffs), min_cells=int(n.min())))
wa = pd.DataFrame(rows); wa.to_csv(f"{OUT}/T28_within_subcluster_scar_vs_normal.csv", index=False)
print("== (a) within-subcluster, genes up in all 3 patients:")
print(wa.pivot(index="subcluster", columns="gene", values="up_in_all3").to_string())
print(wa[wa.gene.isin(["LOX", "SFRP2", "THBS1"])].round(3).to_string(index=False))
del fb

# (b) leave-one-patient-out DE p values
cnt = pd.read_csv(f"{OUT}/pseudobulk_counts_pureFibroblast.csv", index_col=0)
rows = []
for drop in (None, 1, 2, 3):
    keep = [c for c in cnt.columns if drop is None or not c.endswith(f"_{drop}")]
    c = cnt[keep]; c = c.loc[(c >= 10).sum(axis=1) >= (3 if drop is None else 2)]
    md = pd.DataFrame({"group": ["Scar" if x.startswith("BH") else "Normal" for x in c.columns], "patient": ["P" + x.split("_")[1] for x in c.columns]}, index=c.columns)
    dds = DeseqDataSet(counts=c.T, metadata=md, design="~patient + group", quiet=True); dds.deseq2()
    st = DeseqStats(dds, contrast=["group", "Scar", "Normal"], quiet=True); st.summary()
    r = st.results_df
    for g in genes:
        if g in r.index:
            rows.append(dict(left_out="none" if drop is None else f"P{drop}", gene=g, log2FC=r.loc[g, "log2FoldChange"], p=r.loc[g, "pvalue"], padj=r.loc[g, "padj"]))
lo = pd.DataFrame(rows); lo.to_csv(f"{OUT}/T29_leave_one_patient_out_DE.csv", index=False)
print("\n== (b) leave-one-patient-out DE"); print(lo.pivot(index="gene", columns="left_out", values="p").round(4).to_string())
print(lo.pivot(index="gene", columns="left_out", values="log2FC").round(2).to_string())

# (c) hypoxia per cell type
ad = sc.read_h5ad(f"{OUT}/adata_annot.h5ad")
idx = np.concatenate([rng.choice(np.where(ad.obs["sample"] == s)[0], min(2000, (ad.obs["sample"] == s).sum()), replace=False) for s in ad.obs["sample"].unique()])
ad = ad[np.sort(idx)].copy()
prog = dc.op.progeny(organism="human", top=500)
ad = ad[:, ad.var_names.isin(prog["target"].unique())].copy()
dc.mt.ulm(data=ad, net=prog)
acts = dc.pp.get_obsm(ad, "score_ulm").to_df()
acts["sample"] = ad.obs["sample"].values; acts["ct"] = ad.obs["cell_type"].astype(str).values
rows = []
for ct, sub in acts.groupby("ct"):
    m = sub.groupby("sample")[["Hypoxia", "TGFb"]].mean()
    if len(m) < 6: continue
    for pw in ["Hypoxia", "TGFb"]:
        d = [m.loc[f"BH_{i}", pw] - m.loc[f"ZC_{i}", pw] for i in (1, 2, 3)]
        rows.append(dict(cell_type=ct, pathway=pw, diff_P1=d[0], diff_P2=d[1], diff_P3=d[2], up_in_all3=all(x > 0 for x in d)))
hy = pd.DataFrame(rows); hy.to_csv(f"{OUT}/T30_hypoxia_by_celltype.csv", index=False)
print("\n== (c) pathway activity scar - normal by cell type"); print(hy.round(2).to_string(index=False))
