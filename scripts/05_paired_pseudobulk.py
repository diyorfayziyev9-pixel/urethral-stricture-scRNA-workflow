"""
Step 5. Paired pseudobulk DE (scar vs adjacent normal from the same patient):
design ~ patient + group (GSE347480: BH_i and ZC_i come from patient i)
pure fibroblasts (Schwann removed)
"""
import os, glob, numpy as np, pandas as pd, scanpy as sc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
OUT="results"; RAW="data/GSE347480/raw"
lab = pd.read_csv(f"{OUT}/fibroblast_subcluster_labels.csv", index_col=0)
keep = lab.index[lab.compartment=="Fibroblast"]
cols={}
for f in sorted(glob.glob(f"{RAW}/*_barcodes.tsv.gz")):
    pre=os.path.basename(f).split("barcodes")[0]
    a=sc.read_10x_mtx(RAW,prefix=pre,var_names="gene_symbols",cache=False); a.var_names_make_unique()
    smp="_".join(pre.strip("_").split("_")[1:3]); a.obs_names=[f"{smp}_{b}" for b in a.obs_names]
    cols[smp]=pd.Series(np.asarray(a[a.obs_names.intersection(keep)].X.sum(axis=0)).ravel(),index=a.var_names)
cnt=pd.DataFrame(cols).fillna(0).astype(int); cnt=cnt.loc[(cnt>=10).sum(axis=1)>=3]
cnt.to_csv(f"{OUT}/pseudobulk_counts_pureFibroblast.csv")
md=pd.DataFrame({"group":["Scar" if c.startswith("BH") else "Normal" for c in cnt.columns],
                 "patient":["P"+c.split("_")[1] for c in cnt.columns]},index=cnt.columns)
dds=DeseqDataSet(counts=cnt.T,metadata=md,design="~patient + group",quiet=True); dds.deseq2()
st=DeseqStats(dds,contrast=["group","Scar","Normal"],quiet=True); st.summary()
res=st.results_df.sort_values("pvalue"); res.to_csv(f"{OUT}/T11_DE_pureFibroblast_PAIRED.csv")
for p,l in [(0.05,1),(0.05,0.585),(0.1,0.585)]:
    s=res[(res.padj<p)&(res.log2FoldChange.abs()>l)]
    print(f"padj<{p} |LFC|>{l}: {len(s)} (up {(s.log2FoldChange>0).sum()}, down {(s.log2FoldChange<0).sum()})")
s=res[(res.padj<0.05)&(res.log2FoldChange.abs()>1)]
print("UP:", ", ".join(s[s.log2FoldChange>0].index[:60]))
print("DOWN:", ", ".join(s[s.log2FoldChange<0].index[:60]))
