#!/usr/bin/env bash
# Download all public input data (about 3.5 GB). Run from the repository root:  bash data/download_data.sh
set -euo pipefail
cd "$(dirname "$0")"
GEO=https://ftp.ncbi.nlm.nih.gov/geo
mkdir -p GSE347480/raw GSE209937 rat keloid finngen gtex

# Discovery: urethral scar vs paired normal urethra, scRNA-seq (3 patients)
curl -L -o GSE347480/GSE347480_RAW.tar $GEO/series/GSE347nnn/GSE347480/suppl/GSE347480_RAW.tar
tar -xf GSE347480/GSE347480_RAW.tar -C GSE347480/raw

# circRNA array, urethral scar vs normal
curl -L -o GSE209937/GSE209937_processed_data.txt.gz $GEO/series/GSE209nnn/GSE209937/suppl/GSE209937_processed_data.txt.gz

# Rat urethral injury, day 3 (FPKM)
curl -L -o rat/GSE182642_normal_vs_injured-RNA-expression-levels.xlsx "$GEO/series/GSE182nnn/GSE182642/suppl/GSE182642_normal_vs_injured-RNA-expression-levels.xlsx"

# Keloid tissue RNA-seq and cultured keloid fibroblast array (+ platform annotation)
curl -L -o keloid/GSE158395_exp_fin_geo.csv.gz $GEO/series/GSE158nnn/GSE158395/suppl/GSE158395_exp_fin_geo.csv.gz
curl -L -o keloid/GSE7890_series_matrix.txt.gz $GEO/series/GSE7nnn/GSE7890/matrix/GSE7890_series_matrix.txt.gz
curl -L -o keloid/GPL570.annot.gz $GEO/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz

# FinnGen R12 GWAS summary statistics: urethral stricture (ICD-10 N35)
curl -L -o finngen/finngen_R12_N14_URETHRALSTRICT.gz https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_N14_URETHRALSTRICT.gz

# GTEx v8 cis-eQTL (eGenes for cultured fibroblasts and whole blood)
curl -L -o gtex/GTEx_Analysis_v8_eQTL.tar https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar
tar -xf gtex/GTEx_Analysis_v8_eQTL.tar -C gtex GTEx_Analysis_v8_eQTL/Cells_Cultured_fibroblasts.v8.egenes.txt.gz GTEx_Analysis_v8_eQTL/Whole_Blood.v8.egenes.txt.gz
rm gtex/GTEx_Analysis_v8_eQTL.tar
echo "All data downloaded."
