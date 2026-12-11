"""Step 10b. Robustness: repeat contrast-level PROGENy/CollecTRI after removing dissociation/stress genes from the DE statistic,
and leave-one-patient-out (paired DE re-fitted on 2 patients) for TGFb, Hypoxia, SMAD2/3, HIF1A."""
import numpy as np, pandas as pd, decoupler as dc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
OUT="results"
diss=set(pd.read_csv(f"{OUT}/T16_DE_pureFibroblast_PAIRED_clean.csv",index_col=0).index)
de=pd.read_csv(f"{OUT}/T11_DE_pureFibroblast_PAIRED.csv",index_col=0).dropna(subset=["stat"])
de=de[de.index.isin(diss)]   # T16 = DE table with stress genes and ENSG IDs already removed
prog=dc.op.progeny(organism="human",top=500); coll=dc.op.collectri(organism="human")
out=[]
for name,net in [("PROGENy",prog),("CollecTRI",coll)]:
    es,pv=dc.mt.ulm(data=de[["stat"]].T,net=net)
    t=pd.DataFrame({"t":es.iloc[0],"p":pv.iloc[0]}).sort_values("p"); t["resource"]=name; out.append(t)
    print(f"== {name} without stress genes"); print(t.head(10).round(4).to_string())
pd.concat(out).to_csv(f"{OUT}/T22_activity_contrast_no_stress_genes.csv")
cnt=pd.read_csv(f"{OUT}/pseudobulk_counts_pureFibroblast.csv",index_col=0)
rows=[]
for drop in (1,2,3):
    keep=[c for c in cnt.columns if not c.endswith(f"_{drop}")]
    c=cnt[keep]; c=c.loc[(c>=10).sum(axis=1)>=2]
    md=pd.DataFrame({"group":["Scar" if x.startswith("BH") else "Normal" for x in c.columns],"patient":["P"+x.split("_")[1] for x in c.columns]},index=c.columns)
    dds=DeseqDataSet(counts=c.T,metadata=md,design="~patient + group",quiet=True); dds.deseq2()
    st=DeseqStats(dds,contrast=["group","Scar","Normal"],quiet=True); st.summary()
    r=st.results_df.dropna(subset=["stat"]); r=r[r.index.isin(diss)]
    ep,_=dc.mt.ulm(data=r[["stat"]].T,net=prog); et,_=dc.mt.ulm(data=r[["stat"]].T,net=coll)
    rows.append(dict(left_out=f"P{drop}",TGFb=ep["TGFb"].iloc[0],Hypoxia=ep["Hypoxia"].iloc[0],MAPK=ep["MAPK"].iloc[0],
                     SMAD3=et["SMAD3"].iloc[0],SMAD2=et["SMAD2"].iloc[0],HIF1A=et["HIF1A"].iloc[0],
                     LOX_lfc=r.loc["LOX","log2FoldChange"],SFRP2_lfc=r.loc["SFRP2","log2FoldChange"]))
lo=pd.DataFrame(rows); lo.to_csv(f"{OUT}/T23_leave_one_patient_out_activity.csv",index=False); print(lo.round(2).to_string())
