## =============================================================================
## bnt_strata.R -- BrainNetTest (original and combined criterion) and minP with a
## user-supplied set of permutations, e.g. permutations within acquisition sites.
## Same computations as run_bnt_both() in methods.R (validated against
## identify_critical_links() of BrainNetTest 0.3.0), except that the permuted edge
## counts come from `perms` instead of unrestricted permutations:
##   perms[[b]][i] = graph whose label graph i receives in replicate b.
## With perms = NULL the package's own unrestricted draws are used (validation).
## Returns, for each criterion, the global p value, s* and the critical edges
## (indices in the column-major order of which(upper.tri())), plus the p-value path.
## =============================================================================
bnt_strata <- function(populations, perms = NULL, B = length(perms), alpha = 0.05,
                       seed = NULL, H = NULL, global_only = FALSE) {
  if (!is.null(seed)) set.seed(seed)
  Npop <- lengths(populations); n1 <- Npop[1]; n2 <- Npop[2]; n <- n1 + n2
  p <- nrow(populations[[1]][[1]]); ut <- edge_index(p)
  freq <- compute_edge_frequencies(populations)
  if (global_only) return(.global_only(populations, freq, perms, B, H))
  edge_df <- rank_edges(compute_edge_pvalues(freq$edge_counts, Npop, method = "fisher",
                                             adjust_method = "none"))
  E <- nrow(edge_df)
  obs <- .bns$.observed_edge_deltas(freq$edge_counts, Npop, 1)
  key <- function(i, j) paste(i, j, sep = "-")
  map <- match(key(edge_df$node1, edge_df$node2), key(obs$indices[, 1], obs$indices[, 2]))
  X <- .bns$.graph_edge_matrix(populations, obs$indices)
  if (is.null(perms)) {
    C_list <- .bns$.permuted_edge_counts(X, Npop, B)
  } else {
    grp <- rep(1:2, Npop)
    W1 <- vapply(perms, function(idx) as.numeric(grp[idx] == 1), numeric(n))
    C1 <- crossprod(X, W1); rm(W1)
    C_list <- list(C1, colSums(X) - C1); rm(C1)
  }
  dall <- .bns$.permuted_edge_deltas(C_list, Npop, 1)
  Tp0 <- colSums(dall); T0 <- sum(obs$deltas)
  dperm <- dall[map, , drop = FALSE]; rm(dall)
  dobs <- obs$deltas[map]
  Po <- c(0, cumsum(dobs))
  Pp <- rbind(0, matrixStats::colCumsums(dperm)); rm(dperm)
  suffix_min <- function(v) rev(cummin(rev(v)))
  c1o <- colSums(X[seq_len(n1), , drop = FALSE])[map]
  ct  <- c1o + colSums(X[n1 + seq_len(n2), , drop = FALSE])[map]
  if (is.null(H)) H <- fisher_table(n1, n2)
  pio <- H[cbind(ct + 1, c1o + 1)]
  pip <- matrix(H[cbind(rep(ct, B) + 1, as.vector(C_list[[1]][map, , drop = FALSE]) + 1)], E)
  rm(C_list)
  Um <- rbind(cbind(suffix_min(pio), apply(pip, 2, suffix_min)), 1); rm(pip)
  Tvals <- function(s) c(T0 - Po[s + 1], Tp0 - Pp[s + 1, ])
  p_original <- function(s) { Tall <- Tvals(s); sum(Tall <= Tall[1]) / (B + 1) }
  p_combined <- function(s) {
    Tall <- Tvals(s); Uall <- Um[s + 1, ]
    Q <- pmin(rank(Tall, ties.method = "max"), rank(Uall, ties.method = "max")) / (B + 1)
    mean(Q <= Q[1])
  }
  p_local <- function(s) { Uall <- Um[s + 1, ]; sum(Uall <= Uall[1]) / (B + 1) }
  fun <- list(combined = p_combined, original = p_original, minP = p_local)
  i <- pmin(edge_df$node1, edge_df$node2); j <- pmax(edge_df$node1, edge_df$node2)
  idx <- (j - 1) * (j - 2) / 2 + i                       # ranked edges -> which(upper.tri())
  if (global_only) return(vapply(fun, function(f) f(0), numeric(1)))
  out <- lapply(fun, function(f) {
    pv <- f(0); s <- 0L
    if (pv[1] <= alpha) repeat { s <- s + 1L; if (s >= E) break
      pv <- c(pv, f(s)); if (pv[length(pv)] > alpha) break }
    k <- if (pv[1] > alpha) 0L else length(pv) - 1L     # s*: first non-significant step
    list(p_global = pv[1], s_star = k, path = pv, critical = idx[seq_len(k)])
  })
  out$minP$critical <- out$minP$path <- NULL; out$minP$s_star <- NULL   # minP: global test only
  out$ranked <- data.frame(edge = idx, node1 = i, node2 = j, p_fisher = edge_df$p_value)
  out$B <- B
  out
}

## Global test only (negative control): the same p values at step 0 as bnt_strata(),
## without ranking the edges (the step-0 statistics do not depend on the ranking);
## Fisher p values from the exact table H, which follows the rule of fisher.test().
## Also reports whether Fisher + BH (q = 0.05) declares any edge.
.global_only <- function(populations, freq, perms, B, H) {
  Npop <- lengths(populations); n1 <- Npop[1]; n <- sum(Npop)
  obs <- .bns$.observed_edge_deltas(freq$edge_counts, Npop, 1)
  X <- .bns$.graph_edge_matrix(populations, obs$indices)
  grp <- rep(1:2, Npop)
  W1 <- vapply(perms, function(idx) as.numeric(grp[idx] == 1), numeric(n))
  C1 <- crossprod(X, W1); C_list <- list(C1, colSums(X) - C1)
  Tp0 <- colSums(.bns$.permuted_edge_deltas(C_list, Npop, 1)); T0 <- sum(obs$deltas)
  c1o <- colSums(X[seq_len(n1), , drop = FALSE]); ct <- colSums(X)
  pio <- H[cbind(ct + 1, c1o + 1)]
  pip <- matrix(H[cbind(rep(ct, B) + 1, as.vector(C1) + 1)], length(ct))
  Tall <- c(T0, Tp0); Uall <- c(min(pio), matrixStats::colMins(pip))
  Q <- pmin(rank(Tall, ties.method = "max"), rank(Uall, ties.method = "max")) / (B + 1)
  c(combined = mean(Q <= Q[1]), original = sum(Tall <= Tall[1]) / (B + 1),
    minP = sum(Uall <= Uall[1]) / (B + 1), bh_any = any(p.adjust(pio, "BH") < 0.05))
}
