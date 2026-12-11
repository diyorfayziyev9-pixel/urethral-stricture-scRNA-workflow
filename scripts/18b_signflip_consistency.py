"""Step 18b. Genes outside the clean universe (stress genes, ENSG IDs) are dropped, as in the main analysis.
 For each sign-flip configuration of the paired design, count DEGs whose
direction agrees with the (relabelled) contrast in all three patient pairs, and whether
the candidate genes are called. Output T35."""
import itertools, numpy as np, pandas as pd, warnings
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
warnings.filterwarnings("ignore")
OUT="results"
cnt=pd.read_csv(f"{OUT}/pseudobulk_counts_pureFibroblast.csv",index_col=0)
cpm=cnt/cnt.sum()*1e6
lr=pd.DataFrame({i:np.log2((cpm[f"BH_{i}"]+1)/(cpm[f"ZC_{i}"]+1)) for i in [1,2,3]})
CLEAN=set(pd.read_csv(f"{OUT}/T16_DE_pureFibroblast_PAIRED_clean.csv",index_col=0).index)  # stress genes and ENSG IDs removed
lists=[]
cand=["LOX","SFRP2","THBS1","C3","PTGDS"]
rows=[]
for flips in itertools.product([0,1],repeat=3):
    if flips[0]==1: continue   # mirror configurations give identical gene sets
    lab=["Scar" if (c.startswith("BH") ^ bool(flips[int(c.split('_')[1])-1])) else "Normal" for c in cnt.columns]
    md=pd.DataFrame({"group":lab,"patient":["P"+c.split("_")[1] for c in cnt.columns]},index=cnt.columns)
    dds=DeseqDataSet(counts=cnt.T,metadata=md,design="~patient + group",quiet=True); dds.deseq2()
    st=DeseqStats(dds,contrast=["group","Scar","Normal"],quiet=True); st.summary(); r=st.results_df
    s=r[(r.padj<0.1)&(r.log2FoldChange.abs()>0.585)]
    s=s[s.index.isin(CLEAN)]
    for g,v in s.log2FoldChange.items(): lists.append(dict(flips="".join(map(str,flips)),gene=g,direction="UP" if v>0 else "DOWN"))
    sgn=np.array([-1 if f else 1 for f in flips])
    rel=lr.loc[s.index]*sgn
    cons=(np.sign(rel).eq(np.sign(s.log2FoldChange),axis=0)).all(axis=1)
    p3=lambda g: float(r.loc[g,"padj"]) if g in r.index else np.nan
    rows.append(dict(flips="".join(map(str,flips)),config="observed" if flips==(0,0,0) else "sign-flipped",
        n_DEG=len(s),n_consistent_all3=int(cons.sum()),
        top_genes=";".join(s.sort_values("padj").index[:8]),
        **{f"padj_{g}":p3(g) for g in cand}))
    print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv(f"{OUT}/T35_signflip_consistency.csv",index=False)
pd.DataFrame(lists).to_csv(f"{OUT}/T35b_signflip_gene_lists.csv",index=False)
