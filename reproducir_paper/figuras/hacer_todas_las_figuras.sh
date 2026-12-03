#!/bin/bash
## Redraw the figures from the archived results. Pass --simulations-only to skip ABIDE.
set -e
if [[ $# -gt 1 || ($# -eq 1 && "$1" != "--simulations-only") ]]; then
  echo "Usage: bash figuras/hacer_todas_las_figuras.sh [--simulations-only]" >&2
  exit 2
fi
cd "$(dirname "$0")"
for s in fig_schematic.R fig_isolated.R fig_block.R figure3_blocks_heatmap.R fig_random.R \
         si_null.R si_sweep.R si_curves.R fig_summary.R fig_small_n.R si_worked_example.R \
         make_combined_test.R; do
  echo "== $s"; Rscript "$s" > /dev/null
done
for m in 64 128 32; do echo "== fig_distance.R $m"; Rscript fig_distance.R $m > /dev/null; done
(cd ../figura_distancia_anat && Rscript figure_heatmap.R 64 > /dev/null && Rscript figure_montages.R > /dev/null)
(cd ../figura_aisladas && Rscript figure_paper_isolated.R > /dev/null)
if [[ $# -eq 0 ]]; then
  echo "== Figure 7 and Table 2 (archived ABIDE fits)"
  (cd ../analisis_ABIDE && Rscript render_cached.R)
fi
