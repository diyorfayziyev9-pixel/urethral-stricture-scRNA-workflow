"""Step 19. Figure 7: benchmark of the workflow's core design choices (from T32-T36)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT="results"; FIG="figures"
NORM, SCAR, GREY, INK, INK2, AQUA, VIOL = "#257de0", "#f47230", "#bdbdbd", "#191919", "#666666", "#00b894", "#6a4ce2"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":8,"axes.edgecolor":INK2,"axes.labelcolor":INK,
 "xtick.color":INK2,"ytick.color":INK2,"axes.spines.top":False,"axes.spines.right":False,
 "axes.titlesize":9,"axes.titleweight":"bold","legend.frameon":False})
def tag(ax,l,x=-0.16): ax.text(x,1.08,l,transform=ax.transAxes,fontsize=12,fontweight="bold",va="bottom")
b=pd.read_csv(f"{OUT}/T32_benchmark_DEG_counts.csv"); cons=pd.read_csv(f"{OUT}/T34_direction_consistency.csv")
sf=pd.read_csv(f"{OUT}/T35_signflip_consistency.csv",dtype={"flips":str}); ev=pd.read_csv(f"{OUT}/T36_signflip_external_validation.csv",dtype={"flips":str})
fig=plt.figure(figsize=(7.2,5.4)); gs=fig.add_gridspec(2,2,width_ratios=[1.35,1],hspace=0.62,wspace=0.42)

# A: DEG counts
ax=fig.add_subplot(gs[0,:]); tag(ax,"A",-0.07)
cell=b[b.method=="Cell-level Wilcoxon"]
real=int(cell[cell.comparison.str.startswith("Scar vs normal")].n_DEG.iloc[0])
nulls=cell[cell.comparison.str.contains("between-patient")]
lab=[c.split(" (")[0].replace("Normal","N").replace("Scar","S") for c in nulls.comparison]
pb_un=int(b[b.method.str.startswith("Unpaired")&b.comparison.str.startswith("Scar vs")].n_DEG.iloc[0])
pb_pa_clean=int(sf[sf.config=="observed"].n_DEG.iloc[0])
names=["Scar vs\nnormal"]+lab+["Random\nhalves*","Unpaired\nPB","Paired\nPB"]
vals=[real]+list(nulls.n_DEG)+[0,pb_un,pb_pa_clean]
cols=[SCAR]+[GREY]*len(lab)+[GREY,NORM,NORM]
x=np.arange(len(vals)); ax.bar(x,np.maximum(vals,0.6),color=cols,width=0.7,edgecolor="white",linewidth=1)
for xi,v in zip(x,vals): ax.text(xi,max(v,0.6)*1.15,f"{v:,}",ha="center",va="bottom",fontsize=7,color=INK)
ax.set_yscale("log"); ax.set_ylim(0.5,2e4); ax.set_xticks(x); ax.set_xticklabels(names,fontsize=6.3)
ax.set_ylabel("Genes called (log scale)")
ax.axvspan(0.5,6.5,color="#f4f4f4",zorder=0); ax.text(3.5,9000,"Null: two samples of the same tissue from different patients",ha="center",fontsize=7,color=INK2)
ax.axvline(7.5,color=INK2,lw=0.6,ls=":"); ax.text(4,0.62,"",fontsize=6)
ax.set_title("Cell-level tests detect patient differences larger than the disease contrast",loc="left")
ax.text(0.0,-0.42,"*Random halves of each of the six samples (0 genes in every sample). PB, pseudobulk.\nCell-level: Wilcoxon, adj. p < 0.05, |log2FC| > 0.585.  Pseudobulk: DESeq2, adj. p < 0.1, |log2FC| > 0.585 (paired: stress genes removed).",
        transform=ax.transAxes,fontsize=6.3,color=INK2)

# B: direction consistency
ax=fig.add_subplot(gs[1,0]); tag(ax,"B")
c=cons.set_index("method"); m=["Cell-level Wilcoxon","Paired pseudobulk"]
v=[100*c.loc[k,"frac_same_direction_all_3_patients"] for k in m]; n=[int(c.loc[k,"n_DEG"]) for k in m]
n[1]=pb_pa_clean
ax.barh([0,1],v,color=[SCAR,NORM],height=0.55)
for i,(vv,nn) in enumerate(zip(v,n)): ax.text(vv+2,i,f"{vv:.0f}%  (of {nn} genes)",va="center",fontsize=7)
ax.set_yticks([0,1]); ax.set_yticklabels(["Cell-level\nWilcoxon","Paired\npseudobulk"]); ax.set_xlim(0,135)
ax.set_xticks([0,25,50,75,100]); ax.set_xlabel("Called genes with the same direction in all 3 patients (%)")
ax.invert_yaxis(); ax.set_title("Per-patient agreement",loc="left")

# C: relabelling analysis
ax=fig.add_subplot(gs[1,1]); tag(ax,"C")
order=["000","001","010","011"]; lbl=["Observed","Relabel P3","Relabel P2","Relabel P1"]
def best_p(f):
    e=ev[(ev.flips==f)&(ev.keloid=="vs healthy")].set_index("set")
    A=[e.loc[s,"p"] for s in e.index if (s=="UP" and e.loc[s,"direction"]=="Up") or (s=="DOWN" and e.loc[s,"direction"]=="Down")]
    B=[e.loc[s,"p"] for s in e.index if (s=="UP" and e.loc[s,"direction"]=="Down") or (s=="DOWN" and e.loc[s,"direction"]=="Up")]
    return min(A) if A else 1.0, min(B) if B else 1.0
kp=[-np.log10(best_p(f)[0]) for f in order]; kpm=[-np.log10(best_p(f)[1]) for f in order]
y=np.arange(4)
ax.barh(y-0.18,kp,height=0.34,color=AQUA,label="As labelled")
ax.barh(y+0.18,kpm,height=0.34,color=VIOL,label="Mirror labelling")
ax.axvline(-np.log10(0.05),color=INK2,lw=0.6,ls=":")
for yi,f in zip(y,order):
    r=sf[sf.flips==f].iloc[0]; ax.text(5.0,yi-0.25,f"{int(r.n_DEG)} genes",va="center",fontsize=6.5,color=INK2)
ax.set_yticks(y); ax.set_yticklabels(lbl); ax.invert_yaxis(); ax.set_xlim(0,6.2); ax.set_ylim(3.85,-0.5)
ax.set_xlabel("Keloid replication, −log10 camera p"); ax.set_title("Keloid replication per labelling",loc="left")
ax.text(0.15,3.62,"COMP/ASPN/BGN set: up in 2 of 3 patients",fontsize=6,color=INK2)
ax.legend(fontsize=6.5,loc="upper center",bbox_to_anchor=(0.5,-0.28),ncol=2)
fig.savefig(f"{FIG}/Fig7_benchmark.png",dpi=300,bbox_inches="tight"); fig.savefig(f"{FIG}/Fig7_benchmark.pdf",bbox_inches="tight")
