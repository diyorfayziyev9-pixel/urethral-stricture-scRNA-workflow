"""
Step 9. (a) remove dissociation/stress genes from paired DE (van den Brink et al. 2017 core list + heat-shock)
        (b) localise LOX/SFRP2/THBS1/SERPINE1 to fibroblast subclusters
        (c) paired per-patient change in subcluster proportions
"""
import numpy as np, pandas as pd, scanpy as sc
from scipy import stats
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT="results"; sc.settings.figdir=OUT
diss = set("""FOS FOSB JUN JUNB JUND ATF3 EGR1 EGR2 EGR3 IER2 IER3 IER5 NR4A1 NR4A2 NR4A3 ZFP36 ZFP36L1 DUSP1 DUSP6 BTG2 KLF2 KLF4 KLF6
MAFF CSRNP1 PPP1R15A GADD45B GADD45G CDKN1A SOCS3 HSPA1A HSPA1B HSPA6 HSPA8 HSPB1 HSPE1 HSPD1 HSPH1 HSP90AA1 DNAJB1 DNAJA1 CYR61 CCN1 CTGF CCN2 MYC RHOB SERPINE2 ADM""".split())
res = pd.read_csv(f"{OUT}/T11_DE_pureFibroblast_PAIRED.csv", index_col=0)
res["dissociation_gene"] = res.index.isin(diss)
clean = res[~res.dissociation_gene & ~res.index.str.startswith("ENSG")].copy()
clean.to_csv(f"{OUT}/T16_DE_pureFibroblast_PAIRED_clean.csv")
s = clean[(clean.padj<0.1)&(clean.log2FoldChange.abs()>0.585)]
print("clean paired DEG (padj<0.1,|LFC|>0.585):", len(s)); print(s[["baseMean","log2FoldChange","padj"]].round(4).to_string())

fb = sc.read_h5ad(f"{OUT}/adata_fibroblast.h5ad")
genes = ["LOX","SFRP2","THBS1","SERPINE1","POSTN","COL1A1","C3","PTGDS","PI16","SOX10"]
sc.pl.dotplot(fb, genes, groupby="sub", standard_scale="var", save="_candidate_by_subcluster.png", show=False)
sc.pl.umap(fb, color=["sub","group","LOX","SFRP2"], ncols=4, wspace=0.3, save="_LOX_SFRP2.png", show=False, cmap="Reds")
mean_expr = pd.DataFrame({g: pd.Series(np.asarray(fb[:, g].X.todense()).ravel(), index=fb.obs_names).groupby(fb.obs["sub"], observed=True).mean() for g in genes})
frac = pd.DataFrame({g: pd.Series((np.asarray(fb[:, g].X.todense()).ravel()>0).astype(float), index=fb.obs_names).groupby(fb.obs["sub"], observed=True).mean() for g in genes})
mean_expr.round(3).to_csv(f"{OUT}/T17_candidate_mean_expr_by_subcluster.csv")
print("\nmean log-expr by subcluster:\n", mean_expr.round(2).to_string()); print("\nfraction expressing:\n", frac.round(2).to_string())

# within-subcluster scar vs normal (per-patient pseudobulk means, paired)
print("\nLOX/SFRP2 per patient (mean log-expr in all pure fibroblasts):")
pure = fb[fb.obs.compartment=="Fibroblast"]
for g in ["LOX","SFRP2","THBS1","SERPINE1"]:
    v = pd.Series(np.asarray(pure[:, g].X.todense()).ravel(), index=pure.obs_names).groupby(pure.obs["sample"], observed=True).mean()
    print(g, v.round(3).to_dict())

prop = pd.read_csv(f"{OUT}/T6_fibroblast_subcluster_percent.csv", index_col=0)
rows=[]
for c in prop.columns:
    sc_ = prop.loc[["BH_1","BH_2","BH_3"], c].values; nm = prop.loc[["ZC_1","ZC_2","ZC_3"], c].values
    rows.append(dict(subcluster=c, scar=list(np.round(sc_,1)), normal=list(np.round(nm,1)),
                     increased_in_all_3_patients=bool((sc_>nm).all()), decreased_in_all_3=bool((sc_<nm).all()),
                     paired_t_p=round(stats.ttest_rel(sc_, nm).pvalue,4)))
pr = pd.DataFrame(rows); pr.to_csv(f"{OUT}/T18_subcluster_paired_proportions.csv", index=False); print(pr.to_string())
