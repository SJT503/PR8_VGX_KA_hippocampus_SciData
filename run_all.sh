#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO_ROOT"

if [[ -f "data/fastq/Vehicle_1_R1.fq.gz" ]]; then
  echo "[0/5] Raw FASTQ files detected in data/fastq/ — running PR8 H1N1 8-segment Rsubread screening..."
  Rscript scripts/03_pr8_viral_alignment.R data/fastq
else
  echo "[0/5] Using pre-computed PR8 viral screening summary (place 24 SRA FASTQs in data/fastq/ to re-run from raw reads)."
fi

echo "[1/5] Running DESeq2 pairwise models, PCA, and voomWithQualityWeights..."
Rscript scripts/04_deseq2_and_voom_weights.R

echo "[2/5] Building Six-Axis QC master tables (Tables 1-6 CSVs) and numbers ledger..."
python scripts/05_build_master_qc_tables_and_ledger.py

echo "[3/5] Rendering Main Figures 1-4 (600 DPI PNG + vector PDF)..."
python scripts/fig1_to_fig4_builder.py

echo "[4/5] Rendering Main Figures 5-8 (600 DPI PNG + vector PDF)..."
python scripts/fig5_to_fig8_builder.py

echo "[5/5] Exporting standalone three-line Word tables (Tables 1-6) and Supplementary Table S1..."
python scripts/07_build_standalone_docx_tables_and_supp.py

echo "All technical-validation analyses, Figures 1-8, Tables 1-6, and Supplementary Table S1 reproduced successfully."
