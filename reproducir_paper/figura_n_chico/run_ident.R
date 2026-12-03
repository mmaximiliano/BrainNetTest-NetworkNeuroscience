## run_ident.R -- identification with n graphs per group.
## Usage: N_SIMS=30 Rscript run_ident.R <iso|block|dist> <n> <level>
## Output: results_ident/<ex>_n<n>_<level>/curves_raw.rds (p-value paths of
## BrainNetTest for any alpha <= 0.10, Fisher p values, NBS at six thresholds,
## truth of every simulation). B = 1000.
source("methods.R"); source("common.R")
a <- commandArgs(TRUE); EX <- a[1]; N <- as.integer(a[2]); LEV <- as.numeric(a[3])
N_SIMS <- as.integer(Sys.getenv("N_SIMS", "30")); B <- 1000
SEED0 <- 900000 + 100000 * match(EX, c("iso", "block", "dist")) + 1000 * N + round(100 * LEV)
OUT <- file.path("results_ident", sprintf("%s_n%d_%.2f", EX, N, LEV)); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
ALPHAS <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10); NBS_THR <- c(0.05, 0.02, 0.01, 0.005, 0.002, 0.001)
E <- nrow(ut64); pv <- matrix(NA_real_, E, N_SIMS); paths <- vector("list", N_SIMS); truth <- matrix(FALSE, E, N_SIMS)
nbs <- setNames(lapply(NBS_THR, function(t) matrix(FALSE, E, N_SIMS)), sprintf("NBS p<%g", NBS_THR))
set.seed(SEED0)
for (b in seq_len(N_SIMS)) {
  d <- make_data(EX, N, LEV); pops <- d$pops; truth[, b] <- d$truth
  paths[[b]] <- run_bnt_both(pops, 0.05, B, seed = SEED0 + b, path_alpha = max(ALPHAS))
  rng <- .Random.seed
  nb <- run_nbs(pops, thr_p = NBS_THR, alpha = 0.05, B = B, seed = 10^6 + SEED0 + b)
  assign(".Random.seed", rng, envir = .GlobalEnv)
  for (k in seq_along(NBS_THR)) nbs[[k]][, b] <- nb[[k]]
  pv[, b] <- fisher_pvalues(pops)
  if (b %% 5 == 0) cat(format(Sys.time(), "%H:%M:%S"), "sim", b, "\n")
}
saveRDS(list(ex = EX, n = N, level = LEV, alphas = ALPHAS, nbs_thr = NBS_THR, paths = paths, pvals = pv, nbs = nbs, truth = truth),
        file.path(OUT, "curves_raw.rds"))
cat("done\n")
