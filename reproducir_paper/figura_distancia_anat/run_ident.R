## =============================================================================
## run_ident.R -- identification of the altered edges in the distance model
## (anatomical frame, common.R), for any alpha / q / NBS threshold afterwards.
## Usage: N_SIMS=30 Rscript run_ident.R <n_electrodes: 128|64|32> <lambda_F>
##   lambda_F = 1.5 is the null hypothesis (OUT_ROOT=results_null recommended).
## Output: <OUT_ROOT>/m<n>_<lambda>/curves_raw.rds and meta.rds
##   curves_raw.rds: BrainNetTest p-value paths (any alpha <= 0.10, original and
##   combined), Fisher p values (BH at any q), NBS at six primary thresholds.
## 100 graphs per group, B = 1000.
## =============================================================================
source("methods.R"); source("common.R")
args <- commandArgs(TRUE); N_ELEC <- as.integer(args[1]); LF <- as.numeric(args[2])
N_SIMS <- as.integer(Sys.getenv("N_SIMS", "30")); B <- 1000
OUT <- file.path(Sys.getenv("OUT_ROOT", "results_ident"), sprintf("m%d_%.2f", N_ELEC, LF)); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SEED0 <- 456 + 100000 * match(N_ELEC, c(128, 64, 32)) + round(1000 * LF)
M <- load_montage(N_ELEC); p <- nrow(M$D); ut <- edge_index(p)
truth <- (ut[, 1] %in% M$frontal_idx) | (ut[, 2] %in% M$frontal_idx)
saveRDS(list(electrodes = M$electrodes, coords = M$coords, regions = M$regions, ut = ut, truth = truth,
             distance = M$D[ut]), file.path(OUT, "meta.rds"))
ALPHAS <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10); NBS_THR <- c(0.05, 0.02, 0.01, 0.005, 0.002, 0.001)
pv <- matrix(NA_real_, nrow(ut), N_SIMS); paths <- vector("list", N_SIMS)
nbs <- setNames(lapply(NBS_THR, function(t) matrix(FALSE, nrow(ut), N_SIMS)), sprintf("NBS p<%g", NBS_THR))
set.seed(SEED0)
for (b in seq_len(N_SIMS)) {
  pops <- make_pops(M, LF)
  paths[[b]] <- run_bnt_both(pops, 0.05, B, seed = SEED0 + b, path_alpha = max(ALPHAS))
  rng <- .Random.seed
  nb <- run_nbs(pops, thr_p = NBS_THR, alpha = 0.05, B = B, seed = 10^6 + SEED0 + b)
  assign(".Random.seed", rng, envir = .GlobalEnv)
  for (k in seq_along(NBS_THR)) nbs[[k]][, b] <- nb[[k]]
  pv[, b] <- fisher_pvalues(pops)
  if (b %% 5 == 0) cat("sim", b, "\n")
}
saveRDS(list(alphas = ALPHAS, nbs_thr = NBS_THR, paths = paths, pvals = pv, nbs = nbs), file.path(OUT, "curves_raw.rds"))
cat("done\n")
