#!/usr/bin/env bash
# Reproduces Figure 6 (worked example) from public inputs.
# Usage:  cd worked_example && bash run_all.sh
set -euo pipefail
cd "$(dirname "$0")"
source config.sh
mkdir -p out work logs

step() { echo "== $1"; shift; "$@" > "logs/$(date +%s)_${STEP_NAME}.log" 2>&1 || { echo "FAILED, see logs/"; exit 1; }; }

STEP_NAME=00_download;  step "0  download inputs"            bash scripts/00_download_inputs.sh
STEP_NAME=01_go;        step "1  GO gene sets"               python3 scripts/01_build_go_assets.py --outdir out
STEP_NAME=02_select;    step "2  select samples"             python3 scripts/02_select_samples.py
STEP_NAME=02b_table;     step "2b Supplementary Table 36"    python3 scripts/02b_selection_table.py --audit out/design_audit.tsv --outdir out
STEP_NAME=03_matrix;    step "3  build count matrix"         bash scripts/03_build_matrix.sh
STEP_NAME=04_de;        step "4  within-BioProject DE"       Rscript scripts/04_within_study_de.R
STEP_NAME=05_core;      step "5  core sets + GO enrichment"  Rscript scripts/05_core_sets.R
STEP_NAME=06_figure;    step "6  Figure 6"                   Rscript scripts/06_figure.R

if [[ "${SR_RUN_DIAGNOSTICS:-0}" == 1 ]]; then
  for f in scripts/diagnostics/*.R; do
    STEP_NAME="diag_$(basename "$f" .R)"; step "diagnostic $(basename "$f")" Rscript "$f"
  done
fi

echo "== checking outputs against expected/"
md5sum -c expected/outputs.md5
echo "done: out/Figure_worked_example.pdf"
