## run_all_nbs_aislados.R -- runs "NBS aislados" on the 60 conditions of run_all.R
## and draws the paper's isolated-endpoint figure (requires run_all.R results).
## Usage: Rscript run_all_nbs_aislados.R   (about 1.3 h on one core)
grid <- expand.grid(P1 = c(0.5, 0.7), K = c(1, 2, 8, 16, 32, 64), nodes = c(128, 64, 32), N = c(100, 50))
grid <- grid[2 * grid$K <= grid$nodes, ]
rscript <- file.path(R.home("bin"), "Rscript")
for (i in seq_len(nrow(grid))) { g <- grid[i, ]
  args <- c("run_nbs_aislados.R", g$N, g$nodes, g$K, format(g$P1, nsmall = 1), 30)
  cat(format(Sys.time(), "%H:%M"), sprintf("[%d/%d]", i, nrow(grid)), paste(args[-1], collapse = " "), "\n")
  if (system2(rscript, args, stdout = FALSE) != 0) stop("failed: ", paste(args[-1], collapse = " ")) }
if (system2(rscript, "figure_paper_isolated.R") != 0) stop("figure_paper_isolated.R failed")
cat("done\n")
