## =============================================================================
## run_power.R -- power to detect THAT the populations differ, random altered
## edges (common.R). Same tests as figura_potencia_global/run_power.R.
## The null hypothesis (P1 = 0.20) is the same model as for the isolated edges
## of Example 1 (every edge 0.20 in both groups), so the 300 null simulations of
## figura_potencia_global/results/isolated64_K2_0.20.csv are used for it.
## Usage: N_SIMS=200 Rscript run_power.R <K> <P1>
## Output: results_power/random64_K<K>_<P1>.csv (one row per simulation)
## =============================================================================
source("methods.R"); source("common.R")
args <- commandArgs(TRUE); K <- as.integer(args[1]); P1 <- as.numeric(args[2])
N_SIMS <- as.integer(Sys.getenv("N_SIMS", "200")); B <- 1000
SEED0 <- 800000 + 1000 * K + round(1000 * P1) + as.integer(Sys.getenv("SEED_OFFSET", "0"))
rows <- vector("list", N_SIMS); set.seed(SEED0)
for (b in seq_len(N_SIMS)) {
  pops <- make_random(K, P1)$pops
  g <- run_bnt_both(pops, 0.05, B, seed = SEED0 + b, variants = c("original", "combined", "local"), path_alpha = 0)
  rng <- .Random.seed
  nb <- run_nbs(pops, thr_p = c(0.05, 0.01, 0.001), alpha = 0.05, B = B, seed = 10^6 + SEED0 + b)
  assign(".Random.seed", rng, envir = .GlobalEnv)
  pv <- fisher_pvalues(pops); m <- length(pv)
  rows[[b]] <- data.frame(sim = b, p_T = g$original[1], p_comb = g$combined[1], p_U = g$local[1],
    p_simes = min(1, min(m * sort(pv) / seq_len(m))), nbs_005 = any(nb[[1]]), nbs_001 = any(nb[[2]]), nbs_0001 = any(nb[[3]]))
  if (b %% 10 == 0) cat(format(Sys.time(), "%H:%M:%S"), "sim", b, "\n")
}
out <- do.call(rbind, rows); out$model <- sprintf("random64_K%d", K); out$level <- P1
write.csv(out, file.path("results_power", sprintf("random64_K%d_%.3f%s.csv", K, P1, Sys.getenv("OUT_SUFFIX", ""))), row.names = FALSE)
cat("done\n")
