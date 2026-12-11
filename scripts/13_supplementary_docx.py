"""Build Supplementary Material (Word): Tables S1-S10 + Figure S1 from the result CSVs."""
import pandas as pd, numpy as np, docx
from docx.shared import Pt, Inches
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
from docx.enum.section import WD_ORIENT
R="results"; OUT="results/Supplementary_Material.docx"
d=docx.Document()
st=d.styles["Normal"]; st.font.name="Times New Roman"; st.font.size=Pt(11)
st.element.rPr.rFonts.set(qn("w:eastAsia"),"Times New Roman")
for h in ["Heading 1","Heading 2","Title"]:
    d.styles[h].font.name="Times New Roman"; d.styles[h].font.color.rgb=docx.shared.RGBColor(0,0,0)
sec=d.sections[0]; sec.left_margin=sec.right_margin=Inches(0.8)

def fmt(v):
    if isinstance(v,(float,np.floating)):
        if pd.isna(v): return ""
        a=abs(v)
        if a!=0 and (a<0.001 or a>=1e5): return f"{v:.2e}"
        return f"{v:.3f}" if a<10 else f"{v:.1f}"
    return str(v)

def table(df, title, note=None, size=8):
    d.add_heading(title, level=2)
    t=d.add_table(rows=1, cols=len(df.columns)); t.style="Table Grid"
    for i,c in enumerate(df.columns):
        cell=t.rows[0].cells[i]; cell.text=str(c)
        for r in cell.paragraphs[0].runs: r.font.bold=True; r.font.size=Pt(size)
    for _,row in df.iterrows():
        cells=t.add_row().cells
        for i,v in enumerate(row):
            cells[i].text=fmt(v)
            for r in cells[i].paragraphs[0].runs: r.font.size=Pt(size)
    if note:
        p=d.add_paragraph(note); p.runs[0].font.size=Pt(9); p.runs[0].italic=True
    d.add_paragraph()

d.add_heading("Supplementary Material", level=0)
d.add_paragraph("A Robustness-First Workflow for Small Paired Single-Cell Datasets Reveals a Hypoxia-Associated LOX–SFRP2 Fibroblast Programme in Human Urethral Stricture")
d.add_paragraph("Contents: Tables S1–S14; Figure S1. Full result tables (all genes, all interactions) are provided as CSV files in the data package.")

t=pd.read_csv(f"{R}/T1_qc_per_sample.csv")
t.columns=["Sample","Tissue","Barcodes","Cells after QC","Median genes/cell","Median UMI/cell","Cells after doublet removal"]
table(t,"Table S1. Quality control per sample (GSE347480)","Sample names: BH = scar, ZC = matched normal urethra; the number is the patient.")

t=pd.read_csv(f"{R}/T3_celltype_composition_percent.csv").rename(columns={"sample":"Sample"})
table(t,"Table S2. Cell-type composition per sample (% of cells)")

t=pd.read_csv(f"{R}/T16_DE_pureFibroblast_PAIRED_clean.csv",index_col=0).dropna(subset=["padj"]).sort_values("pvalue").head(50)
t=t[["baseMean","log2FoldChange","lfcSE","pvalue","padj"]].reset_index().rename(columns={"index":"Gene","log2FoldChange":"log2FC","lfcSE":"SE","pvalue":"p","padj":"Adjusted p"})
t.columns=["Gene"]+list(t.columns[1:])
table(t,"Table S3. Paired pseudobulk differential expression in pure fibroblasts (top 50 genes by p value)","DESeq2, design ~ patient + group; dissociation-stress genes and unannotated Ensembl IDs removed. Full table in the data package.")

mk=pd.read_csv(f"{R}/T5_fibroblast_subcluster_top_markers.csv")
pr=pd.read_csv(f"{R}/T18_subcluster_paired_proportions.csv")
import re
for col in ["scar","normal"]:
    pr[col]=pr[col].apply(lambda x: ", ".join(re.findall(r"[-\d.]+(?=\))", x)) or x)
pr["Top markers"]=[", ".join(mk[str(c)][:8]) for c in pr.subcluster]
pr=pr[["subcluster","Top markers","scar","normal","increased_in_all_3_patients","decreased_in_all_3","paired_t_p"]]
pr.columns=["Subcluster","Top markers (Wilcoxon)","Scar % (P1, P2, P3)","Normal % (P1, P2, P3)","Up in all 3","Down in all 3","Paired t-test p"]
table(pr,"Table S4. Fibroblast subclusters: markers and per-patient proportions","Subcluster 2 = matrix fibroblasts; subcluster 6 = Schwann cells (SOX10, CDH19, PLP1).")

ml=pd.read_csv(f"{R}/T9_ml_leave_pair_out.csv"); ml.columns=["Held-out pair","AUC XGBoost","AUC L1 logistic","Mean P(scar), scar cells","Mean P(scar), normal cells"]
table(ml,"Table S5a. Machine learning, leave-pair-out validation","Same-patient pairs: BH_1+ZC_1, BH_2+ZC_2, BH_3+ZC_3.")
sh=pd.read_csv(f"{R}/T10_shap_gene_importance.csv").head(30)[["gene","mean_abs_shap","direction"]]
sh.columns=["Gene","Mean |SHAP|","Direction"]
table(sh,"Table S5b. Top 30 genes by SHAP importance (XGBoost trained on all patients)")

pa=pd.read_csv(f"{R}/T22_activity_contrast_no_stress_genes.csv",index_col=0)
p1=pa[pa.resource=="PROGENy"].reset_index(); p1.columns=["Pathway","Activity t","p","Resource"]
table(p1[["Pathway","Activity t","p"]],"Table S6a. PROGENy pathway activity, scar vs normal (paired statistic, stress genes removed)")
p2=pa[pa.resource=="CollecTRI"].reset_index().head(20); p2.columns=["Transcription factor","Activity t","p","Resource"]
table(p2[["Transcription factor","Activity t","p"]],"Table S6b. CollecTRI transcription-factor activity, top 20")
lo=pd.read_csv(f"{R}/T23_leave_one_patient_out_activity.csv"); lo.columns=["Left out"]+list(lo.columns[1:])
table(lo,"Table S6c. Leave-one-patient-out robustness (activity t; LOX and SFRP2 log2FC)")
cc=pd.read_csv(f"{R}/T24_activity_without_candidate_genes.csv"); cc.columns=["Footprint","Activity t","p"]
table(cc,"Table S6d. Activity recomputed without the nine differential genes (circularity check)")

li=pd.read_csv(f"{R}/T26_liana_fibroblast_gained_in_scar.csv",index_col=0)
li=li[li.all3_patients].sort_values("delta_log10_mag",ascending=False)
li=li[["source","target","ligand_complex","receptor_complex","magnitude_rank","magnitude_rank_normal","delta_log10_mag"]]
li.columns=["Source","Target","Ligand","Receptor","Magnitude rank, scar","Magnitude rank, normal","Δ −log10 rank"]
li["Receptor"]=li["Receptor"].str.replace("_","/")
table(li,f"Table S7. Ligand–receptor interactions stronger in scar in all three patients (n = {len(li)})","LIANA rank_aggregate, consensus resource. Interactions sent by or received by fibroblasts/Schwann cells.",size=7)

mr=pd.read_csv(f"{R}/T12_MR_eQTL_FinnGen_urethral_stricture.csv")
cand=["LOX","SFRP2","THBS1","SERPINE1","APOE","POSTN","C3","PTGDS","TGFB1","SMAD3","ACTA2","TSHZ1"]
m1=pd.concat([mr.head(15), mr[mr.gene_name.isin(cand)]]).drop_duplicates()
m1=m1[["tissue","gene_name","variant_id","F","OR_per_SD","p_mr","fdr"]]
m1.columns=["eQTL tissue","Gene","Lead variant (GRCh38)","F","OR per SD","p","FDR"]
table(m1,"Table S8. eQTL Mendelian randomisation on FinnGen R12 urethral stricture: top 15 genes and candidate genes","Wald ratio with GTEx v8 lead cis-eQTL. Full results (25,161 gene–tissue tests) in the data package.",size=7)

rat=pd.read_csv(f"{R}/T14_rat_injury_day3_FPKM.csv",index_col=0)
g=[x for x in ["LOX","SFRP2","THBS1","SERPINE1","APOE","POSTN","COL3A1","COL1A1","TGFB1","C3","SOX10"] if x in rat.index]
r=rat.loc[g].reset_index(); r.columns=["Gene"]+list(r.columns[1:])
r["consistent"]=r["consistent"].map({True:"Yes",False:"No"})
table(r,"Table S9. Rat urethral injury, day 3 (GSE182642, FPKM)","Consistent = both injured rats outside the range of both controls (n = 2 per group).")

ci=pd.read_csv(f"{R}/T13_circRNA_scar_vs_normal_limma.csv",index_col=0).head(15).reset_index()
ci=ci[["index","logFC","AveExpr","P.Value","adj.P.Val"]]; ci.columns=["circRNA probe","log2FC","Mean expression","p","Adjusted p"]
table(ci,"Table S10. circRNA array (GSE209937), top 15 probes","limma with array position as covariate; no probe reached adjusted p < 0.05 with |log2FC| > 1.")


wa=pd.read_csv(f"{R}/T28_within_subcluster_scar_vs_normal.csv")
wa=wa[wa.gene.isin(["LOX","SFRP2","THBS1"])]
wa["up_in_all3"]=wa["up_in_all3"].map({True:"Yes",False:"No"})
wa.columns=["Subcluster","Gene","Δ P1","Δ P2","Δ P3","Up in all 3","Min cells/sample"]
table(wa,"Table S11. Expression within fibroblast subclusters (scar − normal mean log expression per patient)","Subclusters with ≥ 20 cells in every sample. Separates expression change from composition shift.")
lo=pd.read_csv(f"{R}/T29_leave_one_patient_out_DE.csv")
lo.columns=["Left out","Gene","log2FC","p","Adjusted p"]
table(lo,"Table S12. Leave-one-patient-out paired DESeq2 for candidate genes")
ca=pd.read_csv(f"{R}/T31_keloid_signature_camera.csv")[["comparison","set","NGenes","Direction","PValue","FDR"]]
ca.columns=["Comparison","Gene set","Genes","Direction","p","FDR"]
table(ca,"Table S13. Signature-level test in keloid (GSE158395, limma camera)","UP = THBS1, LOX, SFRP2, APOE, C11orf96, PDGFRL; DOWN = C3, PTGDS, IGFBP2 (paired urethral fibroblast genes).")
hy=pd.read_csv(f"{R}/T30_hypoxia_by_celltype.csv")
hy["up_in_all3"]=hy["up_in_all3"].map({True:"Yes",False:"No"})
hy.columns=["Cell type","Pathway","Δ P1","Δ P2","Δ P3","Up in all 3"]
table(hy,"Table S14. PROGENy hypoxia and TGF-β activity by cell type (scar − normal per patient)","Single-cell ULM scores averaged per sample (2,000 cells per sample).")

d.add_heading("Figure S1. Negative results", level=2)
d.add_picture("figures/FigS1_negative_results.png", width=Inches(6.5))
p=d.add_paragraph("(A) XGBoost AUC per leave-pair-out fold; orange, held-out scar and normal from the same patient. (B) eQTL Mendelian randomisation on FinnGen R12 urethral stricture (GTEx fibroblast and whole-blood lead cis-eQTLs); candidate genes labelled.")
p.runs[0].font.size=Pt(10)
d.save(OUT); print("saved")
