## =============================================================================
## bnt_extreme.R -- prototype: BrainNetTest's global test and iterative removal
## with statistics that also use the most extreme edges.
##
## Same edge ranking (Fisher p values), same permutations (package internals,
## same seed), same removal rule: remove edges in rank order and stop at the
## first k for which the test on the remaining edges is not significant; the
## removed edges are the critical set. Only the global statistic changes:
##   V0  "BNT"        package statistic: sum of the edge-wise L1 contributions
##                    (p value of Eq. pvalue: #{k: T_k <= T_0} / (B + 1), observed = j = 0)
##   V1  "BNT+max"    min-p combination of {L1 sum, max_e z_e^2}
##   V2  "aSPU"       min-p combination of {sum z^2, sum z^4, sum z^8, max z^2}
##   V3  "Comb"       combined test of the paper (seccion_test_combinado.tex):
##                    T (package statistic) and U = min_e Fisher p value. The
##                    observed sample is element j = 0 of B + 1 values; for every j,
##                    p_global = #{k: T_k <= T_j}/(B+1), p_local = #{k: U_k <= U_j}/(B+1),
##                    Q_j = min(p_global, p_local), P = #{j: Q_j <= Q_0}/(B+1).
##                    Permuted Fisher p values from a hypergeometric table (two populations).
## z_e: pooled two-proportion z statistic of edge e. Min-p combinations are
## calibrated with the same permutations (p values from ranks among the
## observed and the B permuted statistics), so the global test is exact.
## =============================================================================
suppressPackageStartupMessages(library(BrainNetTest))
.bns <- asNamespace("BrainNetTest")

## p values of each of the B+1 values in column order (obs first): share of values >= it
.rank_p <- function(S) { n <- length(S); (n + 1 - rank(S, ties.method = "min")) / n }

## two-sided Fisher p values for every (edge total c, count x in group 1):
## H[c + 1, x + 1], same rule as fisher.test (relative tolerance 1e-7)
fisher_table <- function(n1, n2) {
  n <- n1 + n2; H <- matrix(NA_real_, n + 1, n1 + 1)
  for (cc in 0:n) { lo <- max(0, cc - n2); hi <- min(n1, cc); x <- lo:hi
    d <- dhyper(x, n1, n2, cc)
    H[cc + 1, x + 1] <- vapply(seq_along(x), function(i) min(1, sum(d[d <= d[i] * (1 + 1e-7)])), numeric(1)) }
  H }

bnt_extreme <- function(populations, alpha = 0.05, B = 1000, seed = NULL,
                        variants = c("BNT", "BNT+max", "aSPU", "Comb")) {
  if (!is.null(seed)) set.seed(seed)
  Npop <- lengths(populations); n1 <- Npop[1]; n2 <- Npop[2]; n <- n1 + n2
  freq <- compute_edge_frequencies(populations)
  edge_df <- rank_edges(compute_edge_pvalues(freq$edge_counts, Npop, method = "fisher",
                                             adjust_method = "none"))
  E <- nrow(edge_df)
  obs <- .bns$.observed_edge_deltas(freq$edge_counts, Npop, 1)
  key <- function(i, j) paste(i, j, sep = "-")
  map <- match(key(edge_df$node1, edge_df$node2), key(obs$indices[, 1], obs$indices[, 2]))
  X <- .bns$.graph_edge_matrix(populations, obs$indices)
  C_list <- .bns$.permuted_edge_counts(X, Npop, B)            # same draws as the package
  dperm <- .bns$.permuted_edge_deltas(C_list, Npop, 1)[map, , drop = FALSE]   # E x B, ranked
  dobs <- obs$deltas[map]
  ## z^2 (observed and permuted), ranked edge order
  z2 <- function(c1, c2) { p1 <- c1 / n1; p2 <- c2 / n2; pp <- (c1 + c2) / n
    v <- pp * (1 - pp) * (1 / n1 + 1 / n2); z <- ifelse(v > 0, (p1 - p2)^2 / v, 0); z }
  c1o <- colSums(X[seq_len(n1), , drop = FALSE])[map]; c2o <- colSums(X[n1 + seq_len(n2), , drop = FALSE])[map]
  zo <- z2(c1o, c2o)
  zp <- z2(C_list[[1]][map, , drop = FALSE], C_list[[2]][map, , drop = FALSE])

  ## remaining-edge statistics after removing the first k ranked edges, k = 0..E
  ## stored as (E+1) x (B+1) matrices, column 1 = observed
  suffix_sum <- function(v) rev(cumsum(rev(v)))                       # sum over edges k..E
  suffix_max <- function(v) rev(cummax(rev(v)))
  stat_mat <- function(fun, vo, vp) {
    M <- cbind(fun(vo), apply(vp, 2, fun))                            # E x (B+1): edges k..E
    rbind(M, 0)                                                       # row k+1 = after removing k
  }
  stats <- list()
  if ("BNT" %in% variants || "BNT+max" %in% variants) stats$L1 <- stat_mat(suffix_sum, -dobs, -dperm)
  if (any(c("BNT+max", "aSPU") %in% variants)) stats$max <- stat_mat(suffix_max, zo, zp)
  if ("Comb" %in% variants) {
    ## T as in the package (small = evidence); U = running minimum of Fisher p values
    H <- fisher_table(n1, n2); ct <- c1o + c2o
    pio <- H[cbind(ct + 1, c1o + 1)]
    pip <- matrix(H[cbind(rep(ct, B) + 1, as.vector(C_list[[1]][map, , drop = FALSE]) + 1)], E)
    suffix_min <- function(v) rev(cummin(rev(v)))
    stats$T <- rbind(cbind(suffix_sum(dobs), apply(dperm, 2, suffix_sum)), 0)
    stats$U <- rbind(cbind(suffix_min(pio), apply(pip, 2, suffix_min)), 1)
    attr(stats, "pio") <- pio
  }
  if ("aSPU" %in% variants) {
    stats$s2 <- stat_mat(suffix_sum, zo, zp); stats$s4 <- stat_mat(suffix_sum, zo^2, zp^2)
    stats$s8 <- stat_mat(suffix_sum, zo^4, zp^4) }
  comb_p <- function(rows, k) {                     # min-p combination at step k
    P <- sapply(rows, function(s) .rank_p(stats[[s]][k + 1, ]))       # (B+1) x J
    mp <- if (is.matrix(P)) do.call(pmin, lapply(seq_len(ncol(P)), function(j) P[, j])) else P
    mean(mp <= mp[1])                               # includes the observed: (1 + #)/(B+1)
  }
  pfun <- list(
    "BNT" = function(k) { S <- stats$L1[k + 1, ]; sum(S >= S[1]) / (B + 1) },   # Eq. (pvalue), (B + 1) formulation
    "BNT+max" = function(k) comb_p(c("L1", "max"), k),
    "aSPU" = function(k) comb_p(c("s2", "s4", "s8", "max"), k),
    "Comb" = function(k) {                          # Eq. (pvalue_comb) of the paper, (B + 1) formulation
      Tall <- stats$T[k + 1, ]; Uall <- stats$U[k + 1, ]  # column 1 = observed (j = 0)
      Q <- pmin(rank(Tall, ties.method = "max"), rank(Uall, ties.method = "max")) / (B + 1)
      mean(Q <= Q[1]) })                            # #{j : Q_j <= Q_0} / (B + 1)
  out <- list()
  for (v in variants) {
    p0 <- pfun[[v]](0); k <- 0L
    if (p0 <= alpha) { k <- 1L; while (k < E && pfun[[v]](k) <= alpha) k <- k + 1L }
    crit <- if (p0 <= alpha) edge_df[seq_len(k), c("node1", "node2")] else edge_df[0, c("node1", "node2")]
    out[[v]] <- list(critical = crit, global_p = p0)
  }
  out
}
