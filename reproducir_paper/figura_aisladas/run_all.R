## =============================================================================
## run_all.R -- regenerate the isolated-edge data for both sample sizes.
##
## Conditions: N in {100, 50} graphs per group x nodes in {32, 64, 128} x
## K in {1, 2, 8, 16, 32, 64} isolated altered edges (only K <= nodes / 2, since
## the edges share no node) x P1 in {0.5, 0.7}; 30 simulations each
## (60 conditions, 1800 simulations).
##
## Usage (from this folder):   Rscript run_all.R
##   QUICK <- TRUE runs 2 simulations per condition (about 15 min) into
##   results_quick/ to check that everything works.
## Time with QUICK <- FALSE: about 4.5 h on one core (a 128-node simulation
## takes ~17 s). Interrupted runs resume where they stopped.
## Requirements: R >= 4.0, BrainNetTest 0.2.2, igraph, ggplot2, patchwork.
## =============================================================================
QUICK   <- FALSE
RES_DIR <- if (QUICK) "results_quick" else "results"
N_SIMS  <- if (QUICK) 2 else 30

grid <- expand.grid(P1 = c(0.5, 0.7), K = c(1, 2, 8, 16, 32, 64), nodes = c(128, 64, 32),
                    N = c(100, 50))
grid <- grid[2 * grid$K <= grid$nodes, ]
Sys.setenv(RES_DIR = RES_DIR)
rscript <- file.path(R.home("bin"), "Rscript")
for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  args <- c("run_isolated.R", g$N, g$nodes, g$K, format(g$P1, nsmall = 1), N_SIMS)
  cat(format(Sys.time(), "%H:%M"), sprintf("[%d/%d]", i, nrow(grid)),
      sprintf("N=%d nodes=%d K=%d P1=%.1f\n", g$N, g$nodes, g$K, g$P1))
  if (system2(rscript, args, stdout = FALSE) != 0) stop("run_isolated.R failed: ", paste(args[-1], collapse = " "))
}
if (!QUICK && system2(rscript, "figure_isolated_bh.R") != 0) stop("figure_isolated_bh.R failed")
cat("Completed the isolated-edge study in", RES_DIR, "\n")
