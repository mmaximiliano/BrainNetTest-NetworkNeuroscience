## =============================================================================
## fig_block.R -- Figure for Example 2 (block model): (A) power of the global tests
## as the intra-frontal difference grows from zero (null) to weak; (B, C) edge
## identification at the effect of the example (0.70 -> 0.40), per simulation.
## Block model WITHOUT per-graph variation of the probabilities (version 6).
## Data: ../figura_bloques_v6/power_summary.csv (A) and
## ../figura_bloques_v6/results_ident/blocks_0.40/metrics.csv (B, C).
## Usage: Rscript fig_block.R -> fig_block.pdf/.png
## =============================================================================
source("helpers.R")
gA <- power_panel("blocks", c(blocks = "Block model, 64 nodes"), function(m, l) 0.70 - l,
                  "Decrease of the intra-frontal edge probability in group 2 (0 = null hypothesis)")
gB <- strip_panel("../figura_bloques_v6/results_ident/blocks_0.40/metrics.csv", "tpr", "Proportion of altered\nedges detected (TPR)", c(0.75, 1), seq(0.75, 1, 0.05))
gC <- strip_panel("../figura_bloques_v6/results_ident/blocks_0.40/metrics.csv", "fdp", "Proportion of declared\nedges that are false (FDR)", c(0, 0.20), seq(0, 0.20, 0.05))
g <- gA / (gB | gC) + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = list(c("(A)", "(B)", "(C)")))
save_fig(g, "fig_block", 174, 120)
