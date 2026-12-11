"""
Step 11. Ligand-receptor communication (LIANA rank_aggregate, consensus resource), scar vs normal
 - cell labels: 8 types, with fibroblasts split into MatrixFB (subcluster 2), Schwann (subcluster 6), OtherFB
 - balanced subsample: up to 2,500 cells per sample
 - per condition run; interactions compared by magnitude rank; per-sample runs give patient-level consistency
"""
import numpy as np, pandas as pd, scanpy as sc, liana as li
OUT = "results"; rng = np.random.default_rng(0)
ad = sc.read_h5ad(f"{OUT}/adata_annot.h5ad")
lab = pd.read_csv(f"{OUT}/fibroblast_subcluster_labels.csv", index_col=0)
ct = ad.obs["cell_type"].astype(str)
sub = lab["sub"].astype(str).reindex(ad.obs_names)
ct[sub == "2"] = "MatrixFB"; ct[sub == "6"] = "Schwann"; ct[(ct == "Fibroblast")] = "OtherFB"
ad.obs["ct2"] = pd.Categorical(ct)
idx = np.concatenate([rng.choice(np.where(ad.obs["sample"] == s)[0], min(2500, (ad.obs["sample"] == s).sum()), replace=False)
                      for s in ad.obs["sample"].unique()])
ad = ad[np.sort(idx)].copy()
print(pd.crosstab(ad.obs["ct2"], ad.obs["group"]))

def run(a):
    li.mt.rank_aggregate(a, groupby="ct2", resource_name="consensus", expr_prop=0.1, use_raw=False, verbose=False, n_perms=100, seed=0)
    r = a.uns["liana_res"].copy()
    r["key"] = r.source + "|" + r.target + "|" + r.ligand_complex + "|" + r.receptor_complex
    return r.set_index("key")

res = {g: run(ad[ad.obs.group == g].copy()) for g in ["Scar", "Normal"]}
m = res["Scar"][["source", "target", "ligand_complex", "receptor_complex", "magnitude_rank", "specificity_rank"]].join(
    res["Normal"][["magnitude_rank", "specificity_rank"]], rsuffix="_normal", how="outer")
for c in ["magnitude_rank", "magnitude_rank_normal"]:
    m[c] = m[c].fillna(1.0)
m["delta_log10_mag"] = -np.log10(m.magnitude_rank) + np.log10(m.magnitude_rank_normal)   # >0 = stronger in scar
m.sort_values("delta_log10_mag", ascending=False).to_csv(f"{OUT}/T25_liana_scar_vs_normal.csv")

# per-sample runs -> patient-level consistency for interactions involving MatrixFB / Schwann
per = {}
for s in sorted(ad.obs["sample"].unique()):
    a = ad[ad.obs["sample"] == s].copy()
    keep = a.obs["ct2"].value_counts(); a = a[a.obs["ct2"].isin(keep[keep >= 20].index)].copy()
    per[s] = run(a)["magnitude_rank"]
P = pd.DataFrame(per)
top = m[(m.magnitude_rank < 0.05) & (m.delta_log10_mag > 0.5) & (m.target.isin(["MatrixFB", "OtherFB", "Schwann"]) | m.source.isin(["MatrixFB", "Schwann"]))]
top = top.join(P, how="left")
for i in (1, 2, 3):
    top[f"P{i}_scar_stronger"] = -np.log10(top[f"BH_{i}"].fillna(1)) > -np.log10(top[f"ZC_{i}"].fillna(1))
top["all3_patients"] = top[["P1_scar_stronger", "P2_scar_stronger", "P3_scar_stronger"]].all(axis=1)
top = top.sort_values(["all3_patients", "delta_log10_mag"], ascending=[False, False])
top.to_csv(f"{OUT}/T26_liana_fibroblast_gained_in_scar.csv")
cols = ["source", "target", "ligand_complex", "receptor_complex", "magnitude_rank", "magnitude_rank_normal", "delta_log10_mag", "all3_patients"]
print("interactions gained in scar (fibroblast/Schwann involved):", len(top), "| consistent in all 3 patients:", int(top.all3_patients.sum()))
print(top[cols].head(40).round(4).to_string())
