## =============================================================================
## run_power.R -- power to detect THAT the populations differ, block model without
## per-graph variation (common.R). Same tests as figura_potencia_global/run_power.R:
## p_T, p_comb, p_U (minP), p_simes (Fisher + BH declares an edge iff p_simes < q),
## NBS any component at p < 0.05, 0.01, 0.001. INTRA = 0.70 is the null.
## Usage: N_SIMS=200 Rscript run_power.R <INTRA>
## SEED_OFFSET (environment) gives an independent stream to add simulations.
## Output: results_power/blocks_<INTRA><OUT_SUFFIX>.csv (one row per simulation)
## =============================================================================
source("methods.R"); source("common.R")
INTRA <- as.numeric(commandArgs(TRUE)[1]); N_SIMS <- as.integer(Sys.getenv("N_SIMS", "200")); B <- 1000
SEED0 <- 1000 + round(INTRA * 100) + 50000 + as.integer(Sys.getenv("SEED_OFFSET", "0"))
rows <- vector("list", N_SIMS); set.seed(SEED0)
for (b in seq_len(N_SIMS)) {
  pops <- make_pops(INTRA)
  g <- run_bnt_both(pops, 0.05, B, seed = SEED0 + b, variants = c("original", "combined", "local"), path_alpha = 0)
  rng <- .Random.seed
  nb <- run_nbs(pops, thr_p = c(0.05, 0.01, 0.001), alpha = 0.05, B = B, seed = 10^6 + SEED0 + b)
  assign(".Random.seed", rng, envir = .GlobalEnv)
  pv <- fisher_pvalues(pops); m <- length(pv)
  rows[[b]] <- data.frame(sim = b, p_T = g$original[1], p_comb = g$combined[1], p_U = g$local[1],
    p_simes = min(1, min(m * sort(pv) / seq_len(m))), nbs_005 = any(nb[[1]]), nbs_001 = any(nb[[2]]), nbs_0001 = any(nb[[3]]))
  if (b %% 10 == 0) cat(format(Sys.time(), "%H:%M:%S"), "sim", b, "\n")
}
out <- do.call(rbind, rows); out$model <- "blocks"; out$level <- INTRA
write.csv(out, file.path("results_power", sprintf("blocks_%.2f%s.csv", INTRA, Sys.getenv("OUT_SUFFIX", ""))), row.names = FALSE)
cat("done\n")
