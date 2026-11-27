#!/usr/bin/env bash
# Reproduces every table and figure of Figure 1 and the Supplementary Information (about 20 s).
set -euo pipefail
cd "$(dirname "$0")"
RAW=$(ls data/raw/*.tsv | head -1)
python3 -I src/tcruzi_pipeline.py --input "$RAW" --outdir results \
  --download-date 2026-11-17 --chembl-version "ChEMBL 37" --original-filename "$(basename "$RAW")"
python3 -I src/build_supplement.py results results/supplement/Supplementary_scaffold_analysis.docx
echo "Done. See results/tables, results/figures and results/supplement"
