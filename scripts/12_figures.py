"""
Step 12. Publication figures (Fig. 1-5, Fig. S1), 300 dpi PNG + PDF.
Palette: fixed categorical order (blue, orange, aqua, yellow, magenta, green, violet, red);
Normal = blue, Scar = orange; diverging blue - grey - red for signed effects.
"""
import numpy as np, pandas as pd, scanpy as sc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
OUT = "results"; FIG = "figures"
import os; os.makedirs(FIG, exist_ok=True)
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
NORM, SCAR, GREY, INK, INK2 = "#257de0", "#f47230", "#bdbdbd", "#191919", "#666666"
DIV = LinearSegmentedColormap.from_list("div", ["#257de0", "#efefef", "#ec4647"])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 9, "axes.titleweight": "bold", "legend.frameon": False})
def tag(ax, l, x=-0.14): ax.text(x, 1.10, l, transform=ax.transAxes, fontsize=12, fontweight="bold", va="bottom", ha="left")
def save(fig, n): fig.savefig(f"{FIG}/{n}.png", dpi=300, bbox_inches="tight"); fig.savefig(f"{FIG}/{n}.pdf", bbox_inches="tight"); plt.close(fig)

# ---------------- Fig 1: atlas ----------------
ad = sc.read_h5ad(f"{OUT}/adata_annot.h5ad")
order = ["Fibroblast", "Endothelial", "SMC-Pericyte", "Macrophage", "T-NK", "Epithelial", "B-Plasma", "Mast"]
cmap_ct = dict(zip(order, ["#00b894", "#6a4ce2", "#f2a600", "#ee7fac", "#008a17", "#8c564b", "#0b6e69", "#ec4647"]))  # tissue keeps blue/orange
U = ad.obsm["X_umap"]; ct = ad.obs["cell_type"].astype(str).values; grp = ad.obs["group"].astype(str).values
rng = np.random.default_rng(0); sh = rng.permutation(len(ct))
fig = plt.figure(figsize=(7.2, 5.6)); gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.9], hspace=0.45, wspace=0.35)
ax = fig.add_subplot(gs[0, 0:2]); tag(ax, "A")
ax.scatter(U[sh, 0], U[sh, 1], s=0.3, c=[cmap_ct[c] for c in ct[sh]], linewidths=0, rasterized=True)
for c in order:
    m = np.median(U[ct == c], axis=0); ax.text(m[0], m[1], c, fontsize=7, ha="center", va="center", color=INK,
                                               bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))
ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("UMAP1"); ax.set_ylabel("UMAP2"); ax.set_title(f"{ad.n_obs:,} cells, 3 patients (paired)")
ax = fig.add_subplot(gs[0, 2]); tag(ax, "B")
ax.scatter(U[sh, 0], U[sh, 1], s=0.3, c=[SCAR if g == "Scar" else NORM for g in grp[sh]], linewidths=0, rasterized=True)
ax.set_xticks([]); ax.set_yticks([]); ax.set_title("Tissue")
ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=NORM, label="Normal"), plt.Line2D([], [], marker="o", ls="", color=SCAR, label="Scar")], loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=2, fontsize=7)
ax = fig.add_subplot(gs[1, 0:2]); tag(ax, "C")
markers = ["DCN", "PDGFRA", "PECAM1", "VWF", "ACTA2", "MYH11", "CD68", "C1QA", "CD3E", "NKG7", "KRT13", "EPCAM", "CD79A", "JCHAIN", "TPSAB1", "KIT"]
Xm = ad[:, markers].X.toarray()
mean = pd.DataFrame(Xm).groupby(ct).mean().reindex(order); mean.columns = markers
frac = pd.DataFrame(Xm > 0).groupby(ct).mean().reindex(order); frac.columns = markers
z = (mean - mean.min()) / (mean.max() - mean.min())
yy, xx = np.meshgrid(range(len(order)), range(len(markers)), indexing="ij")
ax.scatter(xx.ravel(), yy.ravel(), s=frac.values.ravel() * 70, c=z.values.ravel(), cmap=LinearSegmentedColormap.from_list("b", ["#e8f1fc", "#0b3d7a"]), linewidths=0)
ax.set_xticks(range(len(markers))); ax.set_xticklabels(markers, rotation=90, fontsize=7); ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=7)
ax.invert_yaxis(); ax.set_xlim(-0.6, len(markers) - 0.4); ax.set_title("Marker genes")
ax.text(1.0, -0.42, "dot size = fraction expressing; colour = scaled mean", transform=ax.transAxes, ha="right", fontsize=6, color=INK2)
ax = fig.add_subplot(gs[1, 2]); tag(ax, "D")
comp = pd.read_csv(f"{OUT}/T3_celltype_composition_percent.csv", index_col=0)[order]
samples = ["ZC_1", "BH_1", "ZC_2", "BH_2", "ZC_3", "BH_3"]; comp = comp.loc[samples]
bottom = np.zeros(len(samples))
for c in order:
    ax.bar(range(len(samples)), comp[c], bottom=bottom, color=cmap_ct[c], width=0.8, edgecolor="white", linewidth=0.6); bottom += comp[c].values
ax.set_xticks(range(len(samples))); ax.set_xticklabels([f"P{s[-1]}\n{'N' if s.startswith('ZC') else 'S'}" for s in samples], fontsize=7)
ax.set_ylabel("% of cells"); ax.set_ylim(0, 100); ax.set_title("Composition (colours as A)")
save(fig, "Fig1_atlas"); del ad, U

# ---------------- Fig 2: paired DE ----------------
fb = sc.read_h5ad(f"{OUT}/adata_fibroblast.h5ad"); pure = fb[fb.obs.compartment == "Fibroblast"]
genes = ["THBS1", "LOX", "SFRP2", "APOE", "C3", "PTGDS"]
pm = pd.DataFrame({g: pd.Series(np.asarray(pure[:, g].X.todense()).ravel(), index=pure.obs_names).groupby(pure.obs["sample"], observed=True).mean() for g in genes})
pm.to_csv(f"{OUT}/T27_per_patient_mean_expr.csv")
de = pd.read_csv(f"{OUT}/T16_DE_pureFibroblast_PAIRED_clean.csv", index_col=0).dropna(subset=["padj"])
fig = plt.figure(figsize=(7.2, 3.4)); gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.35], wspace=0.3)
ax = fig.add_subplot(gs[0, 0]); tag(ax, "A")
sig_up = (de.padj < 0.1) & (de.log2FoldChange > 0.585); sig_dn = (de.padj < 0.1) & (de.log2FoldChange < -0.585)
ax.scatter(de.log2FoldChange, -np.log10(de.padj), s=3, c=GREY, linewidths=0, rasterized=True)
ax.scatter(de.log2FoldChange[sig_up], -np.log10(de.padj[sig_up]), s=12, c=SCAR, linewidths=0)
ax.scatter(de.log2FoldChange[sig_dn], -np.log10(de.padj[sig_dn]), s=12, c=NORM, linewidths=0)
from adjustText import adjust_text
texts = [ax.text(de.loc[g, "log2FoldChange"], -np.log10(de.loc[g, "padj"]), g, fontsize=6.5, fontstyle="italic", color=INK) for g in de[sig_up | sig_dn].index]
adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.5), expand=(1.3, 1.6))
ax.axhline(1, color=GREY, lw=0.6, ls="--"); ax.set_xlabel("log2 fold change, scar vs normal"); ax.set_ylabel("-log10 adjusted p")
ax.set_title("Paired pseudobulk, pure fibroblasts"); ax.set_xlim(-4, 4)
sub = gs[0, 1].subgridspec(2, 3, hspace=0.6, wspace=0.55)
for i, g in enumerate(genes):
    a = fig.add_subplot(sub[i // 3, i % 3])
    if i == 0: tag(a, "B")
    for p in (1, 2, 3):
        n, s = pm.loc[f"ZC_{p}", g], pm.loc[f"BH_{p}", g]
        a.plot([0, 1], [n, s], color=INK2, lw=1, zorder=1)
        a.scatter([0, 1], [n, s], c=[NORM, SCAR], s=18, zorder=2, linewidths=0)
        a.text(1.08, s + (0.0 if p != 2 else 0.0), f"P{p}", fontsize=5.5, va="center", color=INK2)
    a.set_xticks([0, 1]); a.set_xticklabels(["N", "S"]); a.set_xlim(-0.3, 1.35); a.set_title(g, fontsize=8, fontstyle="italic")
    if i % 3 == 0: a.set_ylabel("mean log expr", fontsize=7)
save(fig, "Fig2_paired_DE")

# ---------------- Fig 3: subclusters ----------------
Uf = fb.obsm["X_umap"]; subc = fb.obs["sub"].astype(str).values
fig = plt.figure(figsize=(7.2, 5.4)); gs = fig.add_gridspec(2, 3, hspace=0.5, wspace=0.4)
ax = fig.add_subplot(gs[0, 0]); tag(ax, "A")
hi = {"2": SCAR, "6": "#6a4ce2"}
ax.scatter(Uf[:, 0], Uf[:, 1], s=0.3, c=[hi.get(s, GREY) for s in subc], linewidths=0, rasterized=True)
for s in ["2", "6"]:
    m = np.median(Uf[subc == s], axis=0); ax.text(m[0], m[1], {"2": "Matrix FB (2)", "6": "Schwann (6)"}[s], fontsize=7, ha="center", bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
ax.set_xticks([]); ax.set_yticks([]); ax.set_title(f"Fibroblasts (n = {fb.n_obs:,})")
for j, g in enumerate(["LOX", "SFRP2"]):
    ax = fig.add_subplot(gs[0, 1 + j]); tag(ax, "BC"[j])
    v = np.asarray(fb[:, g].X.todense()).ravel(); o = np.argsort(v)
    ax.scatter(Uf[o, 0], Uf[o, 1], s=0.3, c=v[o], cmap=LinearSegmentedColormap.from_list("s", ["#e6e6e6", "#f9c9ae", "#c4430a"]), linewidths=0, rasterized=True)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_title(g, fontstyle="italic")
ax = fig.add_subplot(gs[1, 0:2]); tag(ax, "D")
gl = ["LOX", "SFRP2", "THBS1", "SERPINE1", "POSTN", "COL1A1", "C3", "PTGDS", "PI16", "SOX10"]
me = pd.read_csv(f"{OUT}/T17_candidate_mean_expr_by_subcluster.csv", index_col=0)[gl]
Xg = np.asarray(fb[:, gl].X.todense()); fr = pd.DataFrame(Xg > 0, columns=gl).groupby(subc).mean().loc[[str(i) for i in me.index]]
zz = (me - me.min()) / (me.max() - me.min())
yy, xx = np.meshgrid(range(len(me)), range(len(gl)), indexing="ij")
ax.scatter(xx.ravel(), yy.ravel(), s=fr.values.ravel() * 60, c=zz.values.ravel(), cmap=LinearSegmentedColormap.from_list("b", ["#e8f1fc", "#0b3d7a"]), linewidths=0)
ax.set_xticks(range(len(gl))); ax.set_xticklabels(gl, rotation=45, ha="right", fontstyle="italic"); ax.set_yticks(range(len(me))); ax.set_yticklabels([f"FB {i}" for i in me.index])
ax.invert_yaxis(); ax.set_title("Candidate genes by subcluster")
ax = fig.add_subplot(gs[1, 2]); tag(ax, "E")
prop = pd.read_csv(f"{OUT}/T6_fibroblast_subcluster_percent.csv", index_col=0)
for k, (s, lab_, col) in enumerate([("2", "Matrix FB", SCAR), ("6", "Schwann", "#6a4ce2")]):
    for p in (1, 2, 3):
        n, sv = prop.loc[f"ZC_{p}", s], prop.loc[f"BH_{p}", s]
        ax.plot([k * 2.6, k * 2.6 + 1], [n, sv], color=col, lw=1.2); ax.scatter([k * 2.6, k * 2.6 + 1], [n, sv], c=[NORM, SCAR], s=16, zorder=3, linewidths=0)
ax.set_yscale("log"); ax.set_xticks([0, 1, 2.6, 3.6]); ax.set_xticklabels(["N", "S", "N", "S"])
ax.text(0.5, 1.02, "Matrix FB", transform=ax.get_xaxis_transform(), ha="center", fontsize=7); ax.text(3.1, 1.02, "Schwann", transform=ax.get_xaxis_transform(), ha="center", fontsize=7)
ax.set_ylabel("% of fibroblast compartment"); ax.set_title("Per-patient share", pad=14)
save(fig, "Fig3_subclusters"); del fb, pure

# ---------------- Fig 4: mechanism ----------------
fig = plt.figure(figsize=(7.2, 6.2)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.25], hspace=0.45, wspace=0.45)
ax = fig.add_subplot(gs[0, 0]); tag(ax, "A")
pr = pd.read_csv(f"{OUT}/T22_activity_contrast_no_stress_genes.csv", index_col=0); pr = pr[pr.resource == "PROGENy"].sort_values("t")
ax.barh(range(len(pr)), pr.t, color=[SCAR if t > 0 else NORM for t in pr.t], height=0.7)
ax.set_yticks(range(len(pr))); ax.set_yticklabels(pr.index); ax.axvline(0, color=INK2, lw=0.6)
ax.set_xlabel("activity t (scar vs normal)"); ax.set_title("Pathway activity (PROGENy)")
ax = fig.add_subplot(gs[0, 1]); tag(ax, "B", x=-0.45)
lo = pd.read_csv(f"{OUT}/T23_leave_one_patient_out_activity.csv", index_col=0)
full = pd.read_csv(f"{OUT}/T22_activity_contrast_no_stress_genes.csv", index_col=0)
cols = ["Hypoxia", "HIF1A", "SMAD2", "SMAD3", "TGFb", "MAPK"]
H = lo[cols].copy(); H.loc["all 3"] = [full.loc[c, "t"] if not isinstance(full.loc[c, "t"], pd.Series) else full.loc[c, "t"].iloc[0] for c in cols]
H = H.loc[["all 3", "P1", "P2", "P3"]]
im = ax.imshow(H.values, cmap=DIV, vmin=-12, vmax=12, aspect="auto")
for i in range(H.shape[0]):
    for j in range(H.shape[1]): ax.text(j, i, f"{H.values[i, j]:.1f}", ha="center", va="center", fontsize=6.5, color=INK)
ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=45, ha="right"); ax.set_yticks(range(4)); ax.set_yticklabels(["All patients", "without P1", "without P2", "without P3"])
ax.set_title("Robustness: leave one patient out"); fig.colorbar(im, ax=ax, shrink=0.7, label="activity t")
ax = fig.add_subplot(gs[1, :]); tag(ax, "C")
li = pd.read_csv(f"{OUT}/T26_liana_fibroblast_gained_in_scar.csv", index_col=0)
li = li[li.all3_patients & (li.source == "MatrixFB")]
pick = li[li.ligand_complex.isin(["POSTN", "SERPINE1", "THBS1", "VEGFA", "TGFB3", "APOE", "LUM", "SPARC", "MMP2", "PLAU"])]
pick = pick[pick.target != "Epithelial"].sort_values("delta_log10_mag", ascending=False).head(16)
lab = pick.ligand_complex + " → " + pick.receptor_complex.str.replace("_", "/") + "  (" + pick.target + ")"
y = np.arange(len(pick))
ax.hlines(y, -np.log10(pick.magnitude_rank_normal), -np.log10(pick.magnitude_rank), color=GREY, lw=1.2)
ax.scatter(-np.log10(pick.magnitude_rank_normal), y, c=NORM, s=22, zorder=3, label="Normal")
ax.scatter(-np.log10(pick.magnitude_rank), y, c=SCAR, s=22, zorder=3, label="Scar")
ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=6.5); ax.invert_yaxis(); ax.set_xlabel("-log10 magnitude rank (LIANA consensus)")
ax.set_title("Matrix-fibroblast signals stronger in scar in all three patients"); ax.legend(loc="upper right", fontsize=7)
save(fig, "Fig4_mechanism")

# ---------------- Fig 5: validation ----------------
ur = pd.read_csv(f"{OUT}/T11_DE_pureFibroblast_PAIRED.csv", index_col=0)
rat = pd.read_csv(f"{OUT}/T14_rat_injury_day3_FPKM.csv", index_col=0)
kel = pd.read_csv(f"{OUT}/T15_keloid_validation_all_genes.csv")
gl = ["LOX", "SFRP2", "THBS1", "SERPINE1", "POSTN", "APOE", "C3", "PTGDS"]
ds = {"Human urethra\n(scRNA, paired)": ur["log2FoldChange"], "Rat urethra\ninjury, day 3": rat["log2FC"],
      "Keloid vs\nhealthy skin": kel[kel.dataset.str.contains("healthy")].set_index("gene")["logFC"],
      "Keloid vs own\nnon-lesional": kel[kel.dataset.str.contains("non-lesional")].set_index("gene")["logFC"],
      "Cultured keloid\nfibroblasts": kel[kel.dataset.str.contains("GSE7890")].set_index("gene")["logFC"]}
padj = {"Human urethra\n(scRNA, paired)": ur["padj"], "Keloid vs\nhealthy skin": kel[kel.dataset.str.contains("healthy")].set_index("gene")["adj.P.Val"],
        "Keloid vs own\nnon-lesional": kel[kel.dataset.str.contains("non-lesional")].set_index("gene")["adj.P.Val"],
        "Cultured keloid\nfibroblasts": kel[kel.dataset.str.contains("GSE7890")].set_index("gene")["adj.P.Val"]}
M = pd.DataFrame({k: v.reindex(gl) for k, v in ds.items()})
fig, ax = plt.subplots(figsize=(6.4, 4.2))
im = ax.imshow(M.values, cmap=DIV, vmin=-4, vmax=4, aspect="auto")
for i, g in enumerate(gl):
    for j, k in enumerate(M.columns):
        v = M.iloc[i, j]; star = ""
        if k in padj:
            q = padj[k].get(g, np.nan); star = "**" if q < 0.01 else ("*" if q < 0.05 else ("†" if q < 0.1 else ""))
        elif k.startswith("Rat"):
            star = "c" if (g in rat.index and bool(rat.loc[g, "consistent"])) else ""
        ax.text(j, i, "n.d." if pd.isna(v) else f"{v:.1f}{star}", ha="center", va="center", fontsize=7, color=INK)
ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, fontsize=6.2); ax.set_yticks(range(len(gl))); ax.set_yticklabels(gl, fontstyle="italic")
ax.xaxis.tick_top(); fig.colorbar(im, ax=ax, shrink=0.75, label="log2 fold change (disease vs control)")
ax.set_title("Cross-species and cross-tissue validation", pad=34)
fig.text(0.01, -0.02, "* adj. p<0.05, ** adj. p<0.01, † adj. p<0.1; c = both injured rats outside the range of both controls (n=2 per group).", fontsize=6, color=INK2)
save(fig, "Fig5_validation")

# ---------------- Fig S1: negative results ----------------
fig = plt.figure(figsize=(7.2, 3.0)); gs = fig.add_gridspec(1, 2, wspace=0.35)
ax = fig.add_subplot(gs[0, 0]); tag(ax, "A")
ml = pd.read_csv(f"{OUT}/T9_ml_leave_pair_out.csv")
paired = ml.held_out.apply(lambda s: s.split("+")[0][-1] == s.split("+")[1][-1])
ax.bar(range(len(ml)), ml.auc_xgb, color=[SCAR if p else GREY for p in paired], width=0.7)
ax.axhline(0.5, color=INK2, ls="--", lw=0.8); ax.set_ylim(0, 1); ax.set_ylabel("AUC (held-out patients)")
ax.set_xticks(range(len(ml))); ax.set_xticklabels(ml.held_out.str.replace("BH_", "S").str.replace("ZC_", "N"), rotation=60, fontsize=6.5)
ax.set_title(f"XGBoost, leave-pair-out (mean AUC {ml.auc_xgb.mean():.2f})"); ax.text(0.02, 0.92, "orange = same-patient pair", transform=ax.transAxes, fontsize=6.5, color=INK2)
ax = fig.add_subplot(gs[0, 1]); tag(ax, "B")
mr = pd.read_csv(f"{OUT}/T12_MR_eQTL_FinnGen_urethral_stricture.csv")
for t, c in [("Fibroblast", NORM), ("Whole_Blood", "#00b894")]:
    d = mr[mr.tissue == t]; ax.scatter(d.b_mr.clip(-4, 4), -np.log10(d.p_mr), s=2, c=c, alpha=0.5, linewidths=0, rasterized=True, label=t.replace("_", " "))
for g in ["LOX", "SFRP2", "THBS1", "C3", "PTGDS", "TSHZ1"]:
    d = mr[mr.gene_name == g].sort_values("p_mr").head(1)
    if len(d): ax.annotate(g, (d.b_mr.clip(-4, 4).iloc[0], -np.log10(d.p_mr.iloc[0])), fontsize=6.5, fontstyle="italic", xytext=(3, 3), textcoords="offset points")
ax.set_xlabel("MR estimate (log OR per SD expression)"); ax.set_ylabel("-log10 p"); ax.legend(fontsize=6.5, markerscale=4, loc="upper left")
ax.set_title("eQTL MR on FinnGen urethral stricture")
save(fig, "FigS1_negative_results")
print("done")
