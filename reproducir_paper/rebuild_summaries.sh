#!/usr/bin/env bash
# Recompute the summaries for the figures, tables and text from saved replicates.
set -euo pipefail
cd "$(dirname "$0")"
run() (cd "$1" && Rscript --vanilla "$2")
run figura_aisladas summarize_identification.R
run figura_aisladas figure_paper_isolated.R
run figura_potencia_global analyze_power.R
for study in figura_bloques_v6 figura_distancia_anat figura_aristas_azar; do
  run "$study" analyze_ident.R
  run "$study" analyze_power.R
done
run . summarize_scenario_power.R
run figura_n_chico analyze.R
run benchmark_v8 summarize_accuracy.R
