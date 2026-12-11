"""Step 18. Benchmark of the workflow's core design choice:
cell-level tests vs unpaired vs paired pseudobulk, with null comparisons
(normal-vs-normal between patients, random within-sample split) and sign-flip permutations
of the paired design. Outputs T32-T34."""
import itertools, numpy as np, pandas as pd, scanpy as sc, warnings
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
warnings.filterwarnings("ignore")
OUT="results"; rng=np.random.default_rng(0)
P_CELL, P_PB, LFC = 0.05, 0.1, 0.585
a=sc.read_h5ad(f"{OUT}/adata_fibroblast.h5ad"); a=a[a.obs.compartment=="Fibroblast"].copy()
cnt=pd.read_csv(f"{OUT}/pseudobulk_counts_pureFibroblast.csv",index_col=0)
genes=[g for g in cnt.index if g in a.var_names]; a=a[:,genes].copy()
print(a.shape, flush=True)

def cell_test(ad_, key, g1, g2, tag):
    sc.tl.rank_genes_groups(ad_, key, groups=[g1], reference=g2, method="wilcoxon", key_added="r")
    r=sc.get.rank_genes_groups_df(ad_, group=g1, key="r").set_index("names")
    n=((r.pvals_adj<P_CELL)&(r.logfoldchanges.abs()>LFC)).sum()
    print(tag, n, flush=True); return r, int(n)

rows=[]
# 1 cell-level scar vs normal
r_cell, n = cell_test(a, "group", "Scar", "Normal", "cell scar vs normal")
rows.append(dict(comparison="Scar vs normal (real contrast)", method="Cell-level Wilcoxon", n_DEG=n))
# 2 null: normal vs normal between patients, scar vs scar
for grp,pre in [("Normal","ZC"),("Scar","BH")]:
    for i,j in itertools.combinations([1,2,3],2):
        b=a[a.obs["sample"].isin([f"{pre}_{i}",f"{pre}_{j}"])].copy()
        b.obs["s"]=b.obs["sample"].astype(str)
        _,n=cell_test(b,"s",f"{pre}_{i}",f"{pre}_{j}",f"null {pre}{i} vs {pre}{j}")
        rows.append(dict(comparison=f"{grp} {i} vs {grp} {j} (between-patient null)", method="Cell-level Wilcoxon", n_DEG=n))
# 3 null: random split within each sample
for smp in sorted(a.obs["sample"].unique()):
    b=a[a.obs["sample"]==smp].copy()
    b.obs["h"]=pd.Categorical(rng.permutation(np.array(["A","B"]*(b.n_obs//2+1))[:b.n_obs]))
    _,n=cell_test(b,"h","A","B",f"split {smp}")
    rows.append(dict(comparison=f"{smp} random halves (within-sample null)", method="Cell-level Wilcoxon", n_DEG=n))

# 4 pseudobulk unpaired / paired and sign-flip permutations
def deseq(labels, paired=True):
    md=pd.DataFrame({"group":labels,"patient":["P"+c.split("_")[1] for c in cnt.columns]},index=cnt.columns)
    dds=DeseqDataSet(counts=cnt.T,metadata=md,design="~patient + group" if paired else "~group",quiet=True); dds.deseq2()
    st=DeseqStats(dds,contrast=["group","Scar","Normal"],quiet=True); st.summary()
    return st.results_df
true=["Scar" if c.startswith("BH") else "Normal" for c in cnt.columns]
res_un=deseq(true,False); res_pa=deseq(true,True)
sig=lambda r:r[(r.padj<P_PB)&(r.log2FoldChange.abs()>LFC)]
rows.append(dict(comparison="Scar vs normal (real contrast)", method="Unpaired pseudobulk (~group)", n_DEG=len(sig(res_un))))
rows.append(dict(comparison="Scar vs normal (real contrast)", method="Paired pseudobulk (~patient + group)", n_DEG=len(sig(res_pa))))
perm=[]
for flips in itertools.product([0,1],repeat=3):
    lab=[]
    for c in cnt.columns:
        p=int(c.split("_")[1]); isscar=c.startswith("BH")
        lab.append("Scar" if (isscar ^ bool(flips[p-1])) else "Normal")
    r=deseq(lab,True); n=len(sig(r))
    kind="observed" if flips in [(0,0,0),(1,1,1)] else "sign-flipped"
    perm.append(dict(flips="".join(map(str,flips)),type=kind,n_DEG=n,min_padj=float(r.padj.min())))
    print("perm",flips,n,flush=True)
perm=pd.DataFrame(perm); perm.to_csv(f"{OUT}/T33_signflip_permutations.csv",index=False)
for _,p in perm[perm.type=="sign-flipped"].iterrows():
    rows.append(dict(comparison=f"Sign-flip {p.flips} (paired null)", method="Paired pseudobulk (~patient + group)", n_DEG=int(p.n_DEG)))
tab=pd.DataFrame(rows); tab.to_csv(f"{OUT}/T32_benchmark_DEG_counts.csv",index=False); print(tab.to_string())

# 5 per-patient direction consistency of each method's DEG list
cpm=cnt/cnt.sum()*1e6
lr=pd.DataFrame({i:np.log2((cpm[f"BH_{i}"]+1)/(cpm[f"ZC_{i}"]+1)) for i in [1,2,3]})
def consist(gs, sign):
    gs=[g for g in gs if g in lr.index]
    if not gs: return np.nan, 0
    s=np.sign(sign.loc[gs]); ok=(np.sign(lr.loc[gs]).eq(s,axis=0)).all(axis=1)
    return float(ok.mean()), len(gs)
cs=r_cell[(r_cell.pvals_adj<P_CELL)&(r_cell.logfoldchanges.abs()>LFC)]
out=[]
for name,gs,sg in [("Cell-level Wilcoxon",cs.index,cs.logfoldchanges),
                   ("Unpaired pseudobulk",sig(res_un).index,sig(res_un).log2FoldChange),
                   ("Paired pseudobulk",sig(res_pa).index,sig(res_pa).log2FoldChange)]:
    f,n=consist(gs,sg); out.append(dict(method=name,n_DEG=n,frac_same_direction_all_3_patients=f))
out=pd.DataFrame(out); out.to_csv(f"{OUT}/T34_direction_consistency.csv",index=False); print(out)
