#!/usr/bin/env bash
# Recreate the simulation inputs to the paper figures in a new directory.
set -euo pipefail
source_dir=$(cd "$(dirname "$0")" && pwd)
mode=${2:-full}
if [[ $# -lt 1 || $# -gt 2 || ( "$mode" != full && "$mode" != smoke ) ]]; then
  echo "Usage: bash rerun_simulations.sh NEW_DIRECTORY [full|smoke]" >&2
  exit 2
fi
Rscript --vanilla -e 'stopifnot(as.character(packageVersion("BrainNetTest")) == "0.3.0")'
mkdir "$1"
out=$(cd "$1" && pwd)
# Copy only code and fixed design inputs. Several original programs resume from
# existing CSV files, so a directory without archived results is essential here.
for study in figura_aisladas figura_potencia_global figura_bloques_v6 figura_distancia_anat \
             figura_aristas_azar figura_n_chico nbs_compare figuras; do
  mkdir "$out/$study"
  cp "$source_dir/$study/"*.R "$out/$study/"
  if [[ -d "$source_dir/$study/data" ]]; then cp -R "$source_dir/$study/data" "$out/$study/"; fi
done
cp "$source_dir/figuras/hacer_todas_las_figuras.sh" "$out/figuras/"
mkdir -p "$out/figura_potencia_global/results"
for study in figura_bloques_v6 figura_distancia_anat figura_aristas_azar figura_n_chico; do
  mkdir "$out/$study/results_power"
done
unset RES_DIR RES_DIR_NBS OUT_ROOT OUT_SUFFIX SEED_OFFSET N_SIMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
run() (
  cd "$out/$1"
  shift
  Rscript --vanilla "$@"
)

if [[ "$mode" == smoke ]]; then
  N_SIMS=1 run figura_potencia_global run_power.R isolated 0.35 64 2
  N_SIMS=1 run figura_bloques_v6 run_power.R 0.62
  N_SIMS=1 run figura_distancia_anat run_power.R 32 1.35
  Rscript --vanilla - "$source_dir" "$out" <<'RSCRIPT'
args <- commandArgs(TRUE)
files <- c("figura_potencia_global/results/isolated64_K2_0.35.csv",
           "figura_bloques_v6/results_power/blocks_0.62.csv",
           "figura_distancia_anat/results_power/m32_1.35.csv")
for (file in files) {
  reference <- read.csv(file.path(args[1], file), nrows = 1)
  actual <- read.csv(file.path(args[2], file))
  stopifnot(isTRUE(all.equal(actual, reference, tolerance = 1e-12)))
  message("Matched archived first replicate: ", file)
}
RSCRIPT
  exit 0
fi

# Example 1. The two K values share the K=2 null run.
run figura_aisladas run_all.R
run figura_aisladas run_all_nbs_aislados.R
N_SIMS=300 run figura_potencia_global run_power.R isolated 0.20 64 2
for p in 0.35 0.40 0.45 0.50; do run figura_potencia_global run_power.R isolated "$p" 64 2; done
for p in 0.30 0.35 0.40 0.45; do run figura_potencia_global run_power.R isolated "$p" 64 8; done
run figura_potencia_global analyze_power.R

# Example 2. A separate, larger null run supplies the localization curves.
for p in 0.40 0.50 0.55 0.60; do run figura_bloques_v6 run_ident.R "$p"; done
N_SIMS=500 OUT_ROOT=results_null run figura_bloques_v6 run_ident.R 0.70
N_SIMS=300 run figura_bloques_v6 run_power.R 0.70
for p in 0.62 0.64 0.66 0.68; do run figura_bloques_v6 run_power.R "$p"; done
run figura_bloques_v6 analyze_ident.R
run figura_bloques_v6 analyze_power.R

# Example 3. Use the anatomically oriented montages.
for nodes in 32 64 128; do run figura_distancia_anat run_ident.R "$nodes" 0.75; done
for effect in 1.00 1.15 1.25; do run figura_distancia_anat run_ident.R 64 "$effect"; done
N_SIMS=300 OUT_ROOT=results_null run figura_distancia_anat run_ident.R 64 1.50
N_SIMS=300 run figura_distancia_anat run_power.R 32 1.50
N_SIMS=500 run figura_distancia_anat run_power.R 64 1.50
N_SIMS=100 run figura_distancia_anat run_power.R 128 1.50
for effect in 1.30 1.35 1.40 1.45; do N_SIMS=150 run figura_distancia_anat run_power.R 32 "$effect"; done
for effect in 1.30 1.35 1.40 1.42 1.44 1.47; do N_SIMS=150 run figura_distancia_anat run_power.R 64 "$effect"; done
for effect in 1.42 1.44 1.46; do N_SIMS=60 run figura_distancia_anat run_power.R 128 "$effect"; done
run figura_distancia_anat analyze_ident.R
run figura_distancia_anat analyze_power.R

# Random altered edges, with 100 repeats for K=8 and 30 for K=32,128.
N_SIMS=100 run figura_aristas_azar run_ident.R 8 0.50
for k in 32 128; do run figura_aristas_azar run_ident.R "$k" 0.50; done
for p in 0.30 0.35 0.40 0.45; do run figura_aristas_azar run_power.R 8 "$p"; done
for p in 0.27 0.30 0.33 0.36; do run figura_aristas_azar run_power.R 32 "$p"; done
run figura_aristas_azar analyze_ident.R
run figura_aristas_azar analyze_power.R
cp "$source_dir/summarize_scenario_power.R" "$out/"
run . summarize_scenario_power.R

# Small samples. Each n=20,50 null contains a second independent batch.
while read -r model null detection identification; do
  for n in 20 50; do
    run figura_n_chico run_power.R "$model" "$n" "$detection"
    run figura_n_chico run_power.R "$model" "$n" "$null"
    SEED_OFFSET=50000 OUT_SUFFIX=_b N_SIMS=300 run figura_n_chico run_power.R "$model" "$n" "$null"
  done
  for n in 20 50 100; do run figura_n_chico run_ident.R "$model" "$n" "$identification"; done
done <<'DESIGNS'
iso 0.20 0.45 0.70
block 0.70 0.62 0.40
dist 1.50 1.35 0.75
DESIGNS
N_SIMS=100 run figura_n_chico run_ident.R iso 100 0.50
run figura_n_chico analyze.R

# Combined-test experiments for Figure S2. Its final block panels are drawn
# from the Example 2 simulations above by figuras/make_combined_test.R.
run nbs_compare run_combined_test.R
bash "$out/figuras/hacer_todas_las_figuras.sh" --simulations-only
echo "Simulation results and figures are in $out"
