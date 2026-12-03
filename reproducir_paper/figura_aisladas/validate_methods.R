## validate_methods.R -- checks run_bnt_both()$original against
## BrainNetTest::identify_critical_links() (package 0.2.2), on 5 data sets with
## 32-128 nodes and 50 or 100 graphs per group. run_bnt_both() uses the (B + 1)
## p value p = #{k: T_k <= T_0} / (B + 1); without ties among the T values this is
## (1 + B * p_pkg) / (B + 1), with p_pkg = #{b: T_b < T_obs} / B the package p value.
## The procedure must therefore give the same critical edges as the package run
## with alpha' = (alpha * (B + 1) - 1) / B, and the same global p value after that
## transformation.
## Usage: Rscript validate_methods.R
source("methods_isolated.R")
gen <- function(P, n) lapply(seq_len(n), function(i) { p <- nrow(P); A <- matrix(0L, p, p); u <- upper.tri(A); A[u] <- rbinom(sum(u), 1, P[u]); A + t(A) })
pos <- function(ce) { if (is.null(ce) || !nrow(ce)) return(integer(0)); i <- pmin(ce$node1, ce$node2); j <- pmax(ce$node1, ce$node2); sort(as.integer((j - 1) * (j - 2) / 2 + i)) }
ok <- TRUE
for (cfg in list(c(32, 1, 0.7, 100), c(64, 8, 0.5, 100), c(64, 2, 0.7, 50), c(128, 16, 0.5, 50), c(128, 32, 0.7, 100))) {
  p <- cfg[1]; K <- cfg[2]; P1 <- cfg[3]; n <- cfg[4]; set.seed(p + K + n)
  pr <- matrix(sample(p)[1:(2 * K)], ncol = 2, byrow = TRUE); Pc <- matrix(0.2, p, p); Pp <- Pc; Pp[pr] <- P1; Pp[pr[, 2:1, drop = FALSE]] <- P1
  pops <- list(gen(Pc, n), gen(Pp, n))
  B <- 1000; alpha <- 0.05; alpha_pkg <- (alpha * (B + 1) - 1) / B
  a <- suppressWarnings(identify_critical_links(pops, alpha = alpha_pkg, n_permutations = B, seed = 3))
  r <- run_bnt_both(pops, alpha, B, seed = 3)
  same <- identical(which(r$original), pos(a$critical_edges)) &&
          isTRUE(all.equal(attr(r$original, "global_p"), (1 + B * a$p_value) / (B + 1)))
  ok <- ok && same
  cat(sprintf("nodes=%3d K=%2d p1=%.1f n=%3d | same as identify_critical_links (alpha'): %s (%d critical edges; combined test: %d)\n",
              p, K, P1, n, same, sum(r$original), sum(r$combined)))
}
cat(if (ok) "ALL IDENTICAL\n" else "DIFFERENCES FOUND\n")
