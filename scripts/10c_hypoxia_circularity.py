"""Step 10c. Circularity check: hypoxia/HIF1A activity recomputed without the candidate genes themselves."""
import pandas as pd, decoupler as dc
OUT="results"
clean=set(pd.read_csv(f"{OUT}/T16_DE_pureFibroblast_PAIRED_clean.csv",index_col=0).index)
de=pd.read_csv(f"{OUT}/T11_DE_pureFibroblast_PAIRED.csv",index_col=0).dropna(subset=["stat"])
de=de[de.index.isin(clean)]
drop=["LOX","THBS1","SFRP2","SERPINE1","APOE","C3","PTGDS","IGFBP2","PDGFRL","C11orf96"]
d2=de.drop(index=[g for g in drop if g in de.index])
prog=dc.op.progeny(organism="human",top=500); coll=dc.op.collectri(organism="human")
ep,pp=dc.mt.ulm(data=d2[["stat"]].T,net=prog); et,pt=dc.mt.ulm(data=d2[["stat"]].T,net=coll)
r=pd.DataFrame({"t":[ep["Hypoxia"].iloc[0],ep["TGFb"].iloc[0],et["HIF1A"].iloc[0],et["SMAD2"].iloc[0],et["SMAD3"].iloc[0]],
                "p":[pp["Hypoxia"].iloc[0],pp["TGFb"].iloc[0],pt["HIF1A"].iloc[0],pt["SMAD2"].iloc[0],pt["SMAD3"].iloc[0]]},
               index=["PROGENy Hypoxia","PROGENy TGFb","CollecTRI HIF1A","CollecTRI SMAD2","CollecTRI SMAD3"])
r.to_csv(f"{OUT}/T24_activity_without_candidate_genes.csv"); print(r.round(5).to_string())
