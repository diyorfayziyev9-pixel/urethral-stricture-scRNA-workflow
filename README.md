# Robustness-first workflow for small paired single-cell datasets

Analysis code for the article:

> Fayziyev D.D., Nizomov Sh.A., Shukurov B.S., Akilov Kh.A. **A Robustness-First Workflow for Small Paired Single-Cell Datasets Reveals a Hypoxia-Associated LOX–SFRP2 Fibroblast Programme in Human Urethral Stricture.** *BioMedInformatics* (submitted, 2026).

Clinical single-cell studies often include only a few patients. This workflow is built for that case: it tests effects within patients, reports every effect patient by patient, and treats machine learning and genetic analyses as stress tests whose failures are reported.

![Workflow](figures/Figure1_workflow.png)

## What the workflow does

| Step | Question | Script(s) |
|---|---|---|
| 1 Atlas | Which cell types are present? | `01_scrna_qc_annotation.py` |
| 2 Sub-clustering | Which fibroblast states exist; are other cells mixed in (Schwann cells)? | `03_mesenchymal_subclustering.py` |
| 3 Paired pseudobulk | Which genes change within patients (DESeq2, `~ patient + group`)? | `02_…`, `05_paired_pseudobulk.py`, `09_localisation.py` |
| 4 Per-patient direction | Does every patient agree? | `09_localisation.py`, `12_figures.py` |
| 5 Leave-one-patient-out | Does any single patient drive the result? | `10b_…`, `14_reviewer_checks.py` |
| 6 Composition vs expression | Is the change in expression, or only in cell-state proportions? | `14_reviewer_checks.py` |
| 7 Mechanism | Which pathways/TFs (PROGENy, CollecTRI) and ligand–receptor signals (LIANA) are consistent? | `10_…`, `10c_…`, `11_cell_communication.py` |
| 8 Validation | Does the programme recur in rat injury and keloid (gene and gene-set level)? | `08_keloid_validation.R`, `15_keloid_signature_camera.R` |
| 9 Stress tests | Patient-held-out ML (XGBoost/SHAP), eQTL Mendelian randomisation, circRNA re-test | `04_…`, `06_…`, `07_…` |
| 10 Benchmark | What does each design choice change? Cell-level vs pseudobulk, between-patient and within-sample nulls, relabelling with outside replication | `18_…`, `18b_…`, `18c_…`, `19_benchmark_figure.py` |

## Data

All inputs are public. Download them (about 3.5 GB) with:

```bash
bash data/download_data.sh
```

| Dataset | Content |
|---|---|
| GEO GSE347480 | scRNA-seq, urethral scar vs paired normal urethra, 3 patients (discovery) |
| GEO GSE182642 | Rat urethral injury vs normal, day 3, bulk RNA-seq |
| GEO GSE158395 | Keloid lesional, non-lesional and healthy skin, RNA-seq |
| GEO GSE7890 | Cultured keloid vs control fibroblasts, Affymetrix GPL570 |
| GEO GSE209937 | circRNA array, urethral scar vs normal |
| FinnGen R12 | GWAS summary statistics, N14_URETHRALSTRICT |
| GTEx v8 | cis-eQTL eGenes, cultured fibroblasts and whole blood |

## Installation

```bash
pip install -r requirements.txt          # Python 3.13
Rscript -e 'install.packages("BiocManager"); BiocManager::install("limma")'   # R 4.3
```

## Running

From the repository root:

```bash
bash run_all.sh
```

Peak memory is about 7 GB (scripts subsample cells where needed). Total run time is about 1–2 hours on 4 cores. Outputs go to `results/` (tables `T1`–`T36`) and `figures/`.

## Outputs and article figures

The tables in `results/` are the exact outputs used in the article. Tables larger than 1 MB are stored gzip-compressed (`.csv.gz`; pandas and R read them directly); re-running the pipeline writes them uncompressed. Figure files in `figures/` follow the article numbering:

| Article | File | Made by |
|---|---|---|
| Figure 1 | `Figure1_workflow.png` | `16_workflow_and_GA.py` |
| Figure 2 | `Figure2_atlas.png` | `12_figures.py` (saved as `Fig1_atlas`) |
| Figure 3 | `Figure3_paired_DE.png` | `12_figures.py` (`Fig2_paired_DE`) |
| Figure 4 | `Figure4_subclusters.png` | `12_figures.py` (`Fig3_subclusters`) |
| Figure 5 | `Figure5_mechanism.png` | `12_figures.py` (`Fig4_mechanism`) |
| Figure 6 | `Figure6_validation.png` | `12_figures.py` (`Fig5_validation`) |
| Figure 7 | `Figure7_benchmark.png` | `19_benchmark_figure.py` (`Fig7_benchmark`) |
| Figure S1 | `FigureS1_negative_results.png` | `12_figures.py` |
| Graphical abstract | `Graphical_abstract.png` | `16_workflow_and_GA.py` |

Key tables: `T16` paired differential expression (stress genes removed), `T18` subcluster proportions per patient, `T22`–`T24` pathway activity and robustness, `T26` ligand–receptor signals consistent in all patients, `T28`–`T31` reviewer-driven robustness checks, `T9`/`T10` machine-learning stress test, `T12` Mendelian randomisation.

## Notes

- Random seeds are fixed (`random_state=0`) throughout.
- Dissociation-stress genes are removed after testing; the list is in `09_localisation.py`.
- An AI assistant (Claude, Anthropic) helped write and document this code; all analyses were reviewed by the authors.

## License and citation

MIT License (see `LICENSE`). Please cite the article and the archived software (Zenodo DOI: https://doi.org/10.5281/zenodo.25090431); see `CITATION.cff`.
