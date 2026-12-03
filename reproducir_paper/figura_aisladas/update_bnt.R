## =============================================================================
## update_bnt.R -- recomputes the two BrainNetTest rows (original and combined
## test) of one condition of results/ with the current methods_isolated.R:
##   * original test and combined test with the (B + 1) formulation of the paper
##     (Eqs. pvalue and pvalue_comb): the observed sample is counted among the
##     B + 1 values, so a p value is never below 1 / (B + 1). The earlier results
##     used the 1/B p value of the package (BrainNetTest 0.2.2).
## The data and permutations are regenerated exactly as in run_isolated.R (same
## seeds); the FDR and NBS rows are not touched. The previous file is kept in
## results_previous/. Running run_isolated.R from scratch gives the same result.
## Usage: Rscript update_bnt.R <N> <nodes> <K> <P1>
## =============================================================================
args <- commandArgs(trailingOnly = TRUE)
N_GROUP <- as.integer(args[1]); p <- as.integer(args[2]); K <- as.integer(args[3]); P1 <- as.numeric(args[4])
P0 <- 0.20; B <- 1000; ALPHA <- 0.05
source("methods_isolated.R")
tag <- sprintf("n%d_p%d_K%d_P%.1f.csv", N_GROUP, p, K, P1)
dir.create("results_previous", showWarnings = FALSE)
if (!file.exists(file.path("results_previous", tag))) invisible(file.copy(file.path("results", tag), file.path("results_previous", tag)))
old <- read.csv(file.path("results_previous", tag))

seed_of <- function(b) 100 * (50000 * (N_GROUP / 50) + 1000 * match(p, c(32, 64, 128)) +
                              100 * match(K, c(1, 2, 8, 16, 32, 64)) + 10 * (P1 == 0.7)) + b
gen <- function(P) lapply(seq_len(N_GROUP), function(i) {
  A <- matrix(0L, p, p); u <- upper.tri(A); A[u] <- rbinom(sum(u), 1, P[u]); A + t(A) })

new <- old
for (b in sort(unique(old$sim))) {
  seed <- seed_of(b); set.seed(seed)
  pr <- matrix(sample(p)[1:(2 * K)], ncol = 2, byrow = TRUE)
  alt <- matrix(FALSE, p, p); alt[pr] <- TRUE; alt <- alt | t(alt)
  Pc <- matrix(P0, p, p); Pp <- Pc; Pp[alt] <- P1
  pops <- list(Group1 = gen(Pc), Group2 = gen(Pp))
  truth <- alt[upper.tri(alt)]
  ## the FDR row checks that the data are the same ones
  fdr <- run_fdr(fisher_pvalues(pops), q = 0.05)
  rf <- old[old$sim == b & old$method == "FDR", ]
  if (rf$true_pos != sum(fdr & truth) || rf$false_pos != sum(fdr & !truth)) stop("data not reproduced: sim ", b)
  bnt <- run_bnt_both(pops, ALPHA, B, seed = seed)
  for (v in c("original", "combined")) {
    d <- bnt[[v]]; i <- which(new$sim == b & new$method == paste("BrainNetTest", v))
    new$true_pos[i] <- sum(d & truth); new$false_pos[i] <- sum(d & !truth)
    new$tpr[i] <- mean(d[truth]); new$any_false[i] <- as.numeric(any(d & !truth))
  }
}
write.csv(new, file.path("results", tag), row.names = FALSE)
for (v in c("original", "combined")) {
  m <- paste("BrainNetTest", v); a <- old[old$method == m, ]; z <- new[new$method == m, ]
  cat(sprintf("%s %-9s changed in %2d/%d simulations (edges: %+d true, %+d false)\n", tag, v,
              sum(a$true_pos != z$true_pos | a$false_pos != z$false_pos), nrow(a),
              sum(z$true_pos - a$true_pos), sum(z$false_pos - a$false_pos)))
}
