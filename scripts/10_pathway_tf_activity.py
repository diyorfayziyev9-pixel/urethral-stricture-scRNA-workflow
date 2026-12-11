"""
Step 10. Pathway (PROGENy) and transcription factor (CollecTRI) activity in pure fibroblasts
 (a) contrast level: ULM on the paired DESeq2 Wald statistic (scar vs normal, ~patient+group)
 (b) sample level: ULM on per-sample pseudobulk log-CPM, paired difference per patient
 (c) subcluster level: mean single-cell activity per fibroblast subcluster
"""
import numpy as np, pandas as pd, scanpy as sc, decoupler as dc
from scipy import stats
OUT = "results"
prog = dc.op.progeny(organism="human", top=500)
coll = dc.op.collectri(organism="human")

de = pd.read_csv(f"{OUT}/T11_DE_pureFibroblast_PAIRED.csv", index_col=0).dropna(subset=["stat"])
mat = de[["stat"]].T.rename(index={"stat": "scar_vs_normal"})
res = {}
for name, net in [("PROGENy", prog), ("CollecTRI", coll)]:
    es, pv = dc.mt.ulm(data=mat, net=net)
    t = pd.DataFrame({"activity_t": es.iloc[0], "p": pv.iloc[0]})
    t["fdr"] = dc.pp.p_adjust_fdr(t["p"].values) if hasattr(dc.pp, "p_adjust_fdr") else stats.false_discovery_control(t["p"].values)
    t = t.sort_values("p"); res[name] = t
    t.to_csv(f"{OUT}/T19_{name}_contrast_activity.csv")
    print(f"\n== {name} (contrast, paired DESeq2 stat) top:"); print(t.head(15).round(4).to_string())

# (b) per-sample pseudobulk activity, paired per patient
cnt = pd.read_csv(f"{OUT}/pseudobulk_counts_pureFibroblast.csv", index_col=0)
lcpm = np.log2(cnt / cnt.sum() * 1e6 + 1)
X = lcpm.T
es_p, _ = dc.mt.ulm(data=X, net=prog)
es_t, _ = dc.mt.ulm(data=X, net=coll)
rows = []
for name, es in [("PROGENy", es_p), ("CollecTRI", es_t)]:
    for feat in es.columns:
        d = [es.loc[f"BH_{i}", feat] - es.loc[f"ZC_{i}", feat] for i in (1, 2, 3)]
        rows.append(dict(resource=name, feature=feat, diff_P1=d[0], diff_P2=d[1], diff_P3=d[2],
                         same_sign_all3=bool(np.all(np.sign(d) == np.sign(d[0])) and d[0] != 0),
                         paired_t_p=stats.ttest_1samp(d, 0).pvalue))
pp = pd.DataFrame(rows); pp.to_csv(f"{OUT}/T20_pathway_TF_paired_per_patient.csv", index=False)
print("\n== PROGENy per-patient differences (scar - normal):")
print(pp[pp.resource == "PROGENy"].round(3).to_string(index=False))

# (c) subcluster-level single-cell activity
fb = sc.read_h5ad(f"{OUT}/adata_fibroblast.h5ad")
sc.pp.subsample(fb, n_obs=6000, random_state=0)   # memory limit; 6,000 cells suffice for subcluster means
fb = fb[:, fb.var_names.isin(prog["target"].unique())].copy()
dc.mt.ulm(data=fb, net=prog)
acts = dc.pp.get_obsm(fb, "score_ulm")
sub = acts.to_df().groupby(fb.obs["sub"].values, observed=True).mean()
sub.round(3).to_csv(f"{OUT}/T21_PROGENy_by_subcluster.csv")
print("\n== PROGENy mean activity by fibroblast subcluster:"); print(sub.round(2).to_string())
key_tf = [t for t in ["SMAD3", "SMAD2", "SMAD4", "ETS1", "TWIST1", "SNAI2", "RUNX1", "RUNX2", "HIF1A", "NFKB1", "RELA", "STAT3", "SOX9", "TEAD1", "YAP1", "SRF", "MRTFA", "CREB3L1", "JUN", "FOS"] if t in res["CollecTRI"].index]
print("\n== selected TFs (contrast):"); print(res["CollecTRI"].loc[key_tf].round(4).to_string())
