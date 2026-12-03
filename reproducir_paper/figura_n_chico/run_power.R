## run_power.R -- detection with n graphs per group; same tests as
## figura_potencia_global/run_power.R. Usage: N_SIMS=200 Rscript run_power.R <ex> <n> <level>
## Output: results_power/<ex>_n<n>_<level><OUT_SUFFIX>.csv (one row per simulation)
## SEED_OFFSET and OUT_SUFFIX (environment) add independent simulations to a level.
source("methods.R"); source("common.R")
a <- commandArgs(TRUE); EX <- a[1]; N <- as.integer(a[2]); LEV <- as.numeric(a[3])
N_SIMS <- as.integer(Sys.getenv("N_SIMS", "200")); B <- 1000
SEED0 <- 950000 + 100000 * match(EX, c("iso", "block", "dist")) + 1000 * N + round(100 * LEV) + as.integer(Sys.getenv("SEED_OFFSET", "0"))
rows <- vector("list", N_SIMS); set.seed(SEED0)
for (b in seq_len(N_SIMS)) {
  pops <- make_data(EX, N, LEV)$pops
  g <- run_bnt_both(pops, 0.05, B, seed = SEED0 + b, variants = c("original", "combined", "local"), path_alpha = 0)
  rng <- .Random.seed
  nb <- run_nbs(pops, thr_p = c(0.05, 0.01, 0.001), alpha = 0.05, B = B, seed = 10^6 + SEED0 + b)
  assign(".Random.seed", rng, envir = .GlobalEnv)
  pv <- fisher_pvalues(pops); m <- length(pv)
  rows[[b]] <- data.frame(sim = b, p_T = g$original[1], p_comb = g$combined[1], p_U = g$local[1],
    p_simes = min(1, min(m * sort(pv) / seq_len(m))), nbs_005 = any(nb[[1]]), nbs_001 = any(nb[[2]]), nbs_0001 = any(nb[[3]]))
  if (b %% 20 == 0) cat(format(Sys.time(), "%H:%M:%S"), "sim", b, "\n")
}
out <- do.call(rbind, rows); out$ex <- EX; out$n <- N; out$level <- LEV
write.csv(out, file.path("results_power", sprintf("%s_n%d_%.2f%s.csv", EX, N, LEV, Sys.getenv("OUT_SUFFIX", ""))), row.names = FALSE)
cat("done\n")
