"""
Step 6. Transcriptome-wide Mendelian randomisation (SMR-style, lead cis-eQTL Wald ratio)
Exposure : GTEx v8 cis-eQTL lead variant per eGene (qval<0.05)
           tissues: Cells_Cultured_fibroblasts (main), Whole_Blood (replication)
Outcome  : FinnGen R12 N14_URETHRALSTRICT (GRCh38; beta for alt allele)
Wald ratio: b = b_out/b_exp ; se = se_out/|b_exp| (first-order)
Instrument strength: F = (slope/slope_se)^2 (kept if F>10)
Note: single-instrument MR cannot separate causality from LD-driven pleiotropy -> needs coloc/HEIDI later.
"""
import gzip, numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

G = "data/gtex/GTEx_Analysis_v8_eQTL"; FG = "data/finngen/finngen_R12_N14_URETHRALSTRICT.gz"; OUT = "results"
tis = {"Fibroblast": f"{G}/Cells_Cultured_fibroblasts.v8.egenes.txt.gz", "Whole_Blood": f"{G}/Whole_Blood.v8.egenes.txt.gz"}
eq = {}
for t, f in tis.items():
    d = pd.read_csv(f, sep="\t", usecols=["gene_id", "gene_name", "variant_id", "chr", "variant_pos", "ref", "alt", "maf", "slope", "slope_se", "qval"])
    d = d[d.qval < 0.05].copy(); d["F"] = (d.slope / d.slope_se) ** 2; d = d[d.F > 10]
    d["chrn"] = d["chr"].str.replace("chr", "").replace({"X": "23"}); d["key"] = d.chrn + ":" + d.variant_pos.astype(str)
    eq[t] = d
need = set(pd.concat(eq.values()).key)
rows = []
with gzip.open(FG, "rt") as fh:
    next(fh)
    for line in fh:
        c = line.split("\t", 10)
        k = c[0] + ":" + c[1]
        if k in need:
            rows.append((k, c[2], c[3], float(c[8]), float(c[9]), float(c[6])))
fg = pd.DataFrame(rows, columns=["key", "fg_ref", "fg_alt", "b_out", "se_out", "p_out"])
allres = []
for t, d in eq.items():
    m = d.merge(fg, on="key")
    same = (m.ref == m.fg_ref) & (m.alt == m.fg_alt); flip = (m.ref == m.fg_alt) & (m.alt == m.fg_ref)
    m = m[same | flip].copy(); m.loc[flip[same | flip].values, "b_out"] *= -1
    m["b_mr"] = m.b_out / m.slope; m["se_mr"] = m.se_out / m.slope.abs()
    m["p_mr"] = 2 * stats.norm.sf(np.abs(m.b_mr / m.se_mr)); m["OR_per_SD"] = np.exp(m.b_mr)
    m["fdr"] = multipletests(m.p_mr, method="fdr_bh")[1]; m["tissue"] = t
    allres.append(m); print(t, "genes tested:", len(m), "| FDR<0.05:", (m.fdr < 0.05).sum(), "| p<0.001:", (m.p_mr < 1e-3).sum())
res = pd.concat(allres)[["tissue", "gene_name", "gene_id", "variant_id", "maf", "slope", "F", "b_out", "p_out", "b_mr", "se_mr", "OR_per_SD", "p_mr", "fdr"]]
res.sort_values("p_mr").to_csv(f"{OUT}/T12_MR_eQTL_FinnGen_urethral_stricture.csv", index=False)
print(res.sort_values("p_mr").head(25).round(5).to_string())

cand = ["THBS1", "LOX", "SFRP2", "APOE", "C3", "PTGDS", "POSTN", "SERPINE1", "COL10A1", "CCL19", "COL11A1", "HMOX1",
        "TGFB1", "CTGF", "CCN2", "ACTA2", "COL1A1", "COL3A1", "ETS1", "SMAD3"]
print("\nCandidate genes:"); print(res[res.gene_name.isin(cand)].sort_values("p_mr").round(4).to_string())
