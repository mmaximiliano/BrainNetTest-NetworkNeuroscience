## =============================================================================
## run_ident.R -- identification with random altered edges (common.R).
## Usage: N_SIMS=30 Rscript run_ident.R <K> <P1>
## Output: results_ident/K<K>_P<P1>/curves_raw.rds: BrainNetTest p-value paths
##   (any alpha <= 0.10, original and combined), Fisher p values (BH at any q),
##   NBS at six primary thresholds, and for every simulation the altered edges
##   and the size of the component (of altered edges) that contains each of them.
## 100 graphs per group, B = 1000.
## =============================================================================
source("methods.R"); source("common.R")
args <- commandArgs(TRUE); K <- as.integer(args[1]); P1 <- as.numeric(args[2])
N_SIMS <- as.integer(Sys.getenv("N_SIMS", "30")); B <- 1000
SEED0 <- 700000 + 1000 * K + round(100 * P1)
OUT <- file.path("results_ident", sprintf("K%d_P%.2f", K, P1)); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
ALPHAS <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10); NBS_THR <- c(0.05, 0.02, 0.01, 0.005, 0.002, 0.001)
E <- N_NODES * (N_NODES - 1) / 2
pv <- matrix(NA_real_, E, N_SIMS); paths <- vector("list", N_SIMS); alts <- vector("list", N_SIMS); csz <- vector("list", N_SIMS)
nbs <- setNames(lapply(NBS_THR, function(t) matrix(FALSE, E, N_SIMS)), sprintf("NBS p<%g", NBS_THR))
set.seed(SEED0)
for (b in seq_len(N_SIMS)) {
  d <- make_random(K, P1); pops <- d$pops; alts[[b]] <- d$alt; csz[[b]] <- altered_component_sizes(d$alt)
  paths[[b]] <- run_bnt_both(pops, 0.05, B, seed = SEED0 + b, path_alpha = max(ALPHAS))
  rng <- .Random.seed
  nb <- run_nbs(pops, thr_p = NBS_THR, alpha = 0.05, B = B, seed = 10^6 + SEED0 + b)
  assign(".Random.seed", rng, envir = .GlobalEnv)
  for (k in seq_along(NBS_THR)) nbs[[k]][, b] <- nb[[k]]
  pv[, b] <- fisher_pvalues(pops)
  if (b %% 5 == 0) cat(format(Sys.time(), "%H:%M:%S"), "sim", b, "\n")
}
saveRDS(list(K = K, P1 = P1, alphas = ALPHAS, nbs_thr = NBS_THR, paths = paths, pvals = pv, nbs = nbs,
             altered = alts, comp_size = csz), file.path(OUT, "curves_raw.rds"))
cat("done\n")
