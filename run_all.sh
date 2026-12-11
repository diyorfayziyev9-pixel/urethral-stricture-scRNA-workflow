#!/usr/bin/env bash
# Run the full workflow in order from the repository root. Peak memory ~7 GB; total run time ~1-2 h on 4 cores.
set -euo pipefail
export NUMBA_NUM_THREADS=${NUMBA_NUM_THREADS:-2}
mkdir -p results figures
run() { echo "== $1"; case "$1" in *.py) python3 -u "scripts/$1";; *.R) Rscript "scripts/$1";; esac; }
for s in 01_scrna_qc_annotation.py 02_fibroblast_pseudobulk_de.py 03_mesenchymal_subclustering.py \
         04_ml_shap_fibroblast.py 05_paired_pseudobulk.py 06_mr_eqtl_finngen.py 07_circRNA_GSE209937.R \
         08_keloid_validation.R 09_localisation.py 10_pathway_tf_activity.py 10b_activity_without_stress_genes.py \
         10c_hypoxia_circularity.py 11_cell_communication.py 14_reviewer_checks.py 15_keloid_signature_camera.R \
         18_benchmark_pseudoreplication.py 18b_signflip_consistency.py 18c_signflip_external_validation.R \
         12_figures.py 19_benchmark_figure.py 16_workflow_and_GA.py 13_supplementary_docx.py; do run "$s"; done
