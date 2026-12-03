## =============================================================================
## run_power.R -- power to detect THAT the populations differ, distance model in
## the anatomical frame (common.R). Same tests as figura_potencia_global/run_power.R:
## p_T, p_comb, p_U (minP), p_simes (Fisher + BH declares an edge iff p_simes < q),
## NBS any component at p < 0.05, 0.01, 0.001. lambda_F = 1.5 is the null.
## Usage: N_SIMS=200 Rscript run_power.R <n_electrodes: 128|64|32> <lambda_F>
## Output: results_power/m<n>_<lambda>.csv (one row per simulation)
## =============================================================================
source("methods.R"); source("common.R")
args <- commandArgs(TRUE); N_ELEC <- as.integer(args[1]); LF <- as.numeric(args[2])
N_SIMS <- as.integer(Sys.getenv("N_SIMS", "200")); B <- 1000
SEED0 <- 777 + 100000 * match(N_ELEC, c(128, 64, 32)) + round(1000 * LF) + as.integer(Sys.getenv("SEED_OFFSET", "0"))
M <- load_montage(N_ELEC)
rows <- vector("list", N_SIMS); set.seed(SEED0)
for (b in seq_len(N_SIMS)) {
  pops <- make_pops(M, LF)
  g <- run_bnt_both(pops, 0.05, B, seed = SEED0 + b, variants = c("original", "combined", "local"), path_alpha = 0)
  rng <- .Random.seed
  nb <- run_nbs(pops, thr_p = c(0.05, 0.01, 0.001), alpha = 0.05, B = B, seed = 10^6 + SEED0 + b)
  assign(".Random.seed", rng, envir = .GlobalEnv)
  pv <- fisher_pvalues(pops); m <- length(pv)
  rows[[b]] <- data.frame(sim = b, p_T = g$original[1], p_comb = g$combined[1], p_U = g$local[1],
    p_simes = min(1, min(m * sort(pv) / seq_len(m))), nbs_005 = any(nb[[1]]), nbs_001 = any(nb[[2]]), nbs_0001 = any(nb[[3]]))
  if (b %% 10 == 0) cat("sim", b, "\n")
}
out <- do.call(rbind, rows); out$n_elec <- N_ELEC; out$level <- LF
write.csv(out, file.path("results_power", sprintf("m%d_%.2f%s.csv", N_ELEC, LF, Sys.getenv("OUT_SUFFIX", ""))), row.names = FALSE)
cat("done\n")
