## =============================================================================
## fig_distance.R -- Example 3 (distance model, anatomical frame) for one montage:
## (A) power of the global tests as the frontal decay rate of group 2 decreases
## from 1.5 (null), (B, C) identification at lambda_F = 0.75 (30 simulations).
## Data: ../figura_distancia_anat (power_summary.csv, results_ident/m<n>_0.75/metrics.csv).
## Usage: Rscript fig_distance.R 64   -> fig_distance64.pdf/.png  (main text)
##        Rscript fig_distance.R 128  -> fig_distance128.pdf/.png (Supporting Information)
##        Rscript fig_distance.R 32   -> fig_distance32.pdf/.png  (Supporting Information)
## =============================================================================
source("helpers.R")
n <- as.integer(commandArgs(TRUE)[1]); m <- paste0("distance", n)
ps <- read.csv("../figura_distancia_anat/power_summary.csv")
lab <- setNames(sprintf("Distance model, %d electrodes%s", n, if (n == 128) "" else " (BioSemi montage)"), m)
gA <- power_panel(m, lab, function(mm, l) 1.5 - l,
                  expression("Decrease of the frontal decay rate in group 2, 1.5 - "*lambda[F]*" (0 = null hypothesis)"), ps = ps)
met <- sprintf("../figura_distancia_anat/results_ident/m%d_0.75/metrics.csv", n)
mm <- read.csv(met); rng <- function(v, pad) { r <- range(mm[mm$method %in% ID_LEV, v]); c(max(0, floor((r[1] - pad) * 50) / 50), min(1, ceiling((r[2] + pad) * 50) / 50)) }
lt <- rng("tpr", 0.01); lf <- rng("fdp", 0.005)
gB <- strip_panel(met, "tpr", "Proportion of altered\nedges detected (TPR)", lt, pretty(lt, 4))
gC <- strip_panel(met, "fdp", "Proportion of declared\nedges that are false (FDR)", lf, pretty(lf, 4))
g <- gA / (gB | gC) + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = list(c("(A)", "(B)", "(C)")))
save_fig(g, sprintf("fig_distance%d", n), 174, 120)
