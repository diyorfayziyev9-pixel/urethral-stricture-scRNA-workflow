"""
Step 16. (a) Workflow figure (new Fig. 1)  (b) Graphical abstract (MDPI: >= 1100 x 560 px, PNG, not a copy of a body figure)
"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
INK, INK2 = "#191919", "#555555"
NORM, SCAR = "#257de0", "#f47230"
C_DATA, C_CORE, C_CHECK, C_VAL, C_NEG = "#e8f1fc", "#fde7da", "#e6f6ef", "#f3eefc", "#f0f0f0"
E_DATA, E_CORE, E_CHECK, E_VAL, E_NEG = "#257de0", "#f47230", "#00a37a", "#6a4ce2", "#888888"
plt.rcParams.update({"font.family": "DejaVu Sans"})

def box(ax, x, y, w, h, title, body, fc, ec, ts=8.5, bs=7):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.12", fc=fc, ec=ec, lw=1.3))
    ax.text(x + w / 2, y + h - 0.16, title, ha="center", va="top", fontsize=ts, fontweight="bold", color=INK)
    if body:
        ax.text(x + w / 2, y + h - 0.46, body, ha="center", va="top", fontsize=bs, color=INK2, linespacing=1.35)

def arrow(ax, x1, y1, x2, y2, c=INK2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=11, color=c, lw=1.2))

# ---------------- (a) workflow ----------------
fig, ax = plt.subplots(figsize=(7.4, 6.4)); ax.set_xlim(0, 10); ax.set_ylim(0.8, 10.4); ax.axis("off")
band = lambda y, t, c: ax.text(0.05, y, t, rotation=90, ha="left", va="center", fontsize=8, fontweight="bold", color=c)
# row 1 data
box(ax, 0.6, 8.75, 4.2, 1.45, "Discovery data", "GSE347480 scRNA-seq\nurethral scar + adjacent normal\n3 patients, paired (6 samples)", C_DATA, E_DATA)
box(ax, 5.2, 8.75, 4.2, 1.45, "Independent data", "Rat injury (GSE182642); keloid (GSE158395,\nGSE7890); circRNA (GSE209937);\nFinnGen + GTEx  \u2192 steps 8\u20139", C_DATA, E_DATA)
band(9.45, "DATA", E_DATA)
# row 2 core
box(ax, 0.6, 6.75, 2.75, 1.6, "1  Atlas", "QC, Scrublet\nHarmony, Leiden\n54,332 cells, 8 types", C_CORE, E_CORE)
box(ax, 3.62, 6.75, 2.75, 1.6, "2  Sub-clustering", "Remove Schwann cells\nfrom fibroblasts\n11 fibroblast states", C_CORE, E_CORE)
box(ax, 6.65, 6.75, 2.75, 1.6, "3  Paired pseudobulk", "DESeq2 ~ patient + group\nstress genes removed\n9 genes", C_CORE, E_CORE)
band(7.55, "CORE", E_CORE)
# row 3 robustness
box(ax, 0.6, 5.05, 2.75, 1.35, "4  Per-patient", "every gene and state\nshown patient by patient", C_CHECK, E_CHECK)
box(ax, 3.62, 5.05, 2.75, 1.35, "5  Leave-one-out", "DE and footprints re-fitted\nwithout each patient", C_CHECK, E_CHECK)
box(ax, 6.65, 5.05, 2.75, 1.35, "6  Composition test", "genes tested within\neach fibroblast state", C_CHECK, E_CHECK)
band(5.7, "CHECKS", E_CHECK)
# row 4 mechanism + validation
box(ax, 0.6, 3.15, 4.2, 1.5, "7  Mechanism", "PROGENy / CollecTRI footprints\n(+ circularity and cell-type checks)\nLIANA, consistent in all patients", C_VAL, E_VAL)
box(ax, 5.2, 3.15, 4.2, 1.5, "8  Cross-species / cross-tissue", "rat injury day 3\nkeloid tissue: gene and set level (camera)\ncultured fibroblasts", C_VAL, E_VAL)
band(3.9, "SUPPORT", E_VAL)
# row 5 negative controls
box(ax, 0.6, 1.0, 8.8, 1.0, "9  Stress tests reported as negative results", "ML with leave-pair-out (patient leakage)   |   eQTL Mendelian randomisation   |   circRNA re-test", C_NEG, E_NEG)
band(1.5, "LIMITS", E_NEG)
arrow(ax, 2.7, 8.75, 2.7, 8.35)
arrow(ax, 3.35, 7.55, 3.62, 7.55); arrow(ax, 6.37, 7.55, 6.65, 7.55)
for x in (1.97, 4.99, 8.02): arrow(ax, x, 6.75, x, 6.4)
arrow(ax, 2.7, 5.05, 2.7, 4.65); arrow(ax, 7.3, 5.05, 7.3, 4.65)
arrow(ax, 5.0, 3.15, 5.0, 2.0)
fig.savefig("figures/Fig1_workflow.png", dpi=300, bbox_inches="tight"); fig.savefig("figures/Fig1_workflow.pdf", bbox_inches="tight"); plt.close(fig)

# ---------------- (b) graphical abstract ----------------
fig = plt.figure(figsize=(11, 5.6), dpi=200)   # 2200 x 1120 px
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 22); ax.set_ylim(0, 11.2); ax.axis("off")
ax.text(11, 10.55, "Small paired single-cell data, analysed robustness-first", ha="center", fontsize=19, fontweight="bold", color=INK)
ax.text(11, 9.85, "Human urethral stricture: scar vs adjacent normal urethra, 3 patients", ha="center", fontsize=12.5, color=INK2)
# left panel: input
ax.add_patch(FancyBboxPatch((0.6, 1.2), 5.6, 7.9, boxstyle="round,pad=0.05,rounding_size=0.3", fc=C_DATA, ec=E_DATA, lw=2))
ax.text(3.4, 8.55, "Input", ha="center", fontsize=15, fontweight="bold", color=E_DATA)
for i, (p, yy) in enumerate([("P1", 7.2), ("P2", 5.6), ("P3", 4.0)]):
    ax.add_patch(plt.Circle((2.2, yy), 0.45, color=NORM)); ax.add_patch(plt.Circle((4.6, yy), 0.45, color=SCAR))
    ax.plot([2.65, 4.15], [yy, yy], color=INK2, lw=1.5); ax.text(3.4, yy + 0.25, p, ha="center", fontsize=11, color=INK)
ax.text(2.2, 3.1, "normal", ha="center", fontsize=11, color=NORM); ax.text(4.6, 3.1, "scar", ha="center", fontsize=11, color=SCAR)
ax.text(3.4, 2.2, "54,332 cells\n18,889 fibroblasts", ha="center", fontsize=12, color=INK, linespacing=1.3)
# middle panel: workflow checks
ax.add_patch(FancyBboxPatch((6.9, 1.2), 8.0, 7.9, boxstyle="round,pad=0.05,rounding_size=0.3", fc=C_CHECK, ec=E_CHECK, lw=2))
ax.text(10.9, 8.55, "Robustness-first workflow", ha="center", fontsize=15, fontweight="bold", color=E_CHECK)
steps = ["Paired pseudobulk (patient-matched)", "Every effect shown per patient", "Leave-one-patient-out re-fits",
         "Composition vs expression test", "Footprints + communication", "Rat and keloid validation", "ML and MR as stress tests"]
for i, s in enumerate(steps):
    yy = 7.6 - i * 0.92
    ax.add_patch(plt.Circle((7.75, yy), 0.28, color=E_CHECK)); ax.text(7.75, yy, str(i + 1), ha="center", va="center", fontsize=10, color="white", fontweight="bold")
    ax.text(8.3, yy, s, va="center", fontsize=12, color=INK)
# right panel: finding
ax.add_patch(FancyBboxPatch((15.4, 1.2), 6.0, 7.9, boxstyle="round,pad=0.05,rounding_size=0.3", fc=C_CORE, ec=E_CORE, lw=2))
ax.text(18.4, 8.55, "Finding", ha="center", fontsize=15, fontweight="bold", color=E_CORE)
ax.text(18.4, 7.6, "Hypoxia / HIF1A", ha="center", fontsize=13.5, color=INK, fontweight="bold")
arrow(ax, 18.4, 7.25, 18.4, 6.55, INK2)
ax.text(18.4, 6.05, "LOX  •  SFRP2  •  THBS1", ha="center", fontsize=15, color=SCAR, fontweight="bold")
ax.text(18.4, 5.45, "matrix-remodelling fibroblasts", ha="center", fontsize=12, color=INK)
arrow(ax, 18.4, 5.1, 18.4, 4.4, INK2)
ax.text(18.4, 3.95, "stiff, recurrent scar", ha="center", fontsize=13.5, color=INK, fontweight="bold")
ax.text(18.4, 2.55, "up in all 3 patients\nrecurs in rat injury and keloid\nlocal target after urethroplasty", ha="center", fontsize=11, color=INK2, linespacing=1.35)
arrow(ax, 6.25, 5.1, 6.85, 5.1, INK2); arrow(ax, 14.95, 5.1, 15.35, 5.1, INK2)
ax.text(11, 0.45, "Negative results reported: cell-level ML learns patient identity (AUC 0.23); no genetic (MR) support.", ha="center", fontsize=11, color=INK2, style="italic")
fig.savefig("figures/Graphical_abstract.png", dpi=200); plt.close(fig)
from PIL import Image; im = Image.open("figures/Graphical_abstract.png"); print("GA size", im.size)
