## =============================================================================
## methods.R -- (figura_potencia_global) as figura_efectos_debiles/methods.R, plus the
## variant "local" of run_bnt_both() (minP test). Originally identical to
## figura_bloques/methods.R and figura_distancia/methods.R, except that
## run_bnt_both() has the optional argument path_alpha (returns the p-value path
## of every removal step, used by run_curves.R to evaluate any alpha).
## (same functions as figura_aisladas/methods_isolated.R). In run_bnt_both() the
## global p value of the original test and the p value of the combined test use
## the (B + 1) formulation of the paper (Eqs. pvalue and pvalue_comb): the observed
## sample is counted among the B + 1 values, so a p value is never below 1 / (B + 1).
##
##   1. BrainNetTest, original test   (identify_critical_links(), package 0.2.2)
##   2. BrainNetTest, combined test   (global L1 statistic T + local statistic
##      U = min Fisher p value, min-p combination calibrated by permutation;
##      Section "A combined test for concentrated differences")
##   3. FDR: edge-wise Fisher exact tests + Benjamini-Hochberg (q = 0.05)
##   4. NBS: Network-Based Statistic (Zalesky et al., 2010) with exact
##      connected components (validated against bctpy nbs_bct and brainGraph)
##
## Every method receives `populations` (list of two lists of binary symmetric
## adjacency matrices) and returns a logical vector over the upper-triangular
## edges, in the column-major order of which(upper.tri()).
## =============================================================================
suppressPackageStartupMessages({
  library(BrainNetTest)
  library(igraph)
})

## Upper-triangular edge index for p nodes (same order as which(upper.tri())).
edge_index <- function(p) which(upper.tri(matrix(0, p, p)), arr.ind = TRUE)

## n x |E| binary matrix of stacked upper triangles and the group labels.
stack_edges <- function(populations) {
  p   <- nrow(populations[[1]][[1]])
  ut  <- upper.tri(matrix(0, p, p))
  X   <- do.call(rbind, lapply(unlist(populations, recursive = FALSE),
                               function(A) A[ut]))
  grp <- rep(seq_along(populations), lengths(populations))
  list(X = X, grp = grp, p = p)
}

## -----------------------------------------------------------------------------
## Marginal Fisher p-values (identical to those used by BrainNetTest's ranking)
## -----------------------------------------------------------------------------
fisher_pvalues <- function(populations) {
  p   <- nrow(populations[[1]][[1]])
  fr  <- compute_edge_frequencies(populations)
  N   <- lengths(populations)
  P   <- compute_edge_pvalues(fr$edge_counts, N, method = "fisher",
                              adjust_method = "none")
  P[upper.tri(P)]
}

run_fdr <- function(pvals, q = 0.05) p.adjust(pvals, "BH") < q

## -----------------------------------------------------------------------------
## 2. Network-Based Statistic
##
## Edge statistic: two-sample pooled-variance t statistic (as in the NBS
## toolbox and the NBR package), computed in closed form for binary data.
## Suprathreshold edges: two-sided p < thr_p (|t| > t_crit, df = n - 2).
## Component size: extent (number of edges). FWER-corrected component p-value:
## proportion of permutations whose largest component is at least as large.
## Edges declared different: all edges in components with corrected p < alpha.
## -----------------------------------------------------------------------------
tstat_binary <- function(c1, c2, n1, n2) {
  m1 <- c1 / n1; m2 <- c2 / n2
  sp2 <- (n1 * m1 * (1 - m1) + n2 * m2 * (1 - m2)) / (n1 + n2 - 2)
  t <- (m1 - m2) / sqrt(sp2 * (1 / n1 + 1 / n2))
  t[!is.finite(t)] <- 0          # zero variance in both groups -> no evidence
  t
}

## Sizes (edge counts) of connected components formed by `edges` (indices into ut)
component_extents <- function(edges, ut, p) {
  if (length(edges) == 0) return(list(sizes = 0, memb_edge = integer(0)))
  g  <- graph_from_edgelist(ut[edges, , drop = FALSE], directed = FALSE)
  g  <- add_vertices(g, max(0, p - vcount(g)))
  cm <- components(g)$membership
  memb_edge <- cm[ut[edges, 1]]
  list(sizes = tabulate(memb_edge), memb_edge = memb_edge)
}

## `perms` (optional): list of B permutations of 1:n (row i of the permuted
## design takes the label of subject perms[[b]][i]), used to replay exactly
## the permutations drawn by another implementation. `details = TRUE` also
## returns observed components, their FWER p-values and the null distribution.
run_nbs <- function(populations, thr_p = c(0.01, 0.005, 0.001), alpha = 0.05,
                    B = 1000, seed = NULL, perms = NULL, details = FALSE) {
  if (!is.null(seed)) set.seed(seed)
  s  <- stack_edges(populations)
  X  <- s$X; grp <- s$grp; p <- s$p
  ut <- edge_index(p)
  n  <- nrow(X); n1 <- sum(grp == 1); n2 <- n - n1

  ## Observed statistics
  c1 <- colSums(X[grp == 1, , drop = FALSE]); ct <- colSums(X)
  t_obs <- tstat_binary(c1, ct - c1, n1, n2)

  ## Permuted statistics via matrix algebra: W is n x B indicator of group 1
  if (is.null(perms)) {
    W <- vapply(seq_len(B), function(b) {
      w <- numeric(n); w[sample.int(n, n1)] <- 1; w }, numeric(n))
  } else {
    B <- length(perms)
    W <- vapply(perms, function(idx) as.numeric(grp[idx] == 1), numeric(n))
  }
  C1 <- crossprod(X, W)                       # |E| x B
  T_perm <- tstat_binary(C1, ct - C1, n1, n2) # recycles ct over columns

  out <- list()
  for (th in thr_p) {
    t_crit <- qt(1 - th / 2, df = n - 2)
    ## Null distribution of the maximal component extent
    max_null <- vapply(seq_len(B), function(b) {
      max(component_extents(which(abs(T_perm[, b]) > t_crit), ut, p)$sizes)
    }, numeric(1))
    ## Observed components
    sup <- which(abs(t_obs) > t_crit)
    ce  <- component_extents(sup, ut, p)
    det <- logical(nrow(ut))
    if (length(sup) > 0) {
      p_comp <- vapply(ce$sizes, function(sz) mean(max_null >= sz), numeric(1))
      keep   <- which(p_comp < alpha)
      det[sup[ce$memb_edge %in% keep]] <- TRUE
    }
    out[[paste0("NBS_p", th)]] <- det
    if (details) {
      p_c <- if (length(sup) > 0) p_comp else numeric(0)
      attr(out[[paste0("NBS_p", th)]], "details") <- list(
        sup = sup, t_obs = t_obs[sup], memb_edge = ce$memb_edge,
        comp_size = ce$sizes, comp_p = p_c, max_null = max_null)
    }
  }
  out
}

## -----------------------------------------------------------------------------

## -----------------------------------------------------------------------------
## BrainNetTest: original and combined test from the same permutations
## -----------------------------------------------------------------------------
## Uses the package internals so that the ranking of the edges, the
## permutations (same seed) and the edge-wise L1 contributions are exactly those
## of identify_critical_links(); the "original" result reproduces that function.
.bns <- asNamespace("BrainNetTest")

## two-sided Fisher p values for every (edge total c, count x in group 1):
## H[c + 1, x + 1]; same rule as fisher.test (relative tolerance 1e-7)
fisher_table <- function(n1, n2) {
  n <- n1 + n2; H <- matrix(NA_real_, n + 1, n1 + 1)
  for (cc in 0:n) { lo <- max(0, cc - n2); hi <- min(n1, cc); x <- lo:hi
    d <- dhyper(x, n1, n2, cc)
    H[cc + 1, x + 1] <- vapply(seq_along(x), function(i) min(1, sum(d[d <= d[i] * (1 + 1e-7)])), numeric(1)) }
  H
}

## variants: any of "original", "combined", "combined_simes". The last one
## replaces the local statistic U (min Fisher p) by the Simes statistic of the
## remaining edges, S = min_i m * pi_(i) / i (the global-null form of
## Benjamini-Hochberg), calibrated by the same permutations.
run_bnt_both <- function(populations, alpha = 0.05, B = 1000, seed = NULL,
                         variants = c("original", "combined"), path_alpha = NULL) {
  if (!is.null(seed)) set.seed(seed)
  Npop <- lengths(populations); n1 <- Npop[1]; n2 <- Npop[2]
  p <- nrow(populations[[1]][[1]]); ut <- edge_index(p)
  freq <- compute_edge_frequencies(populations)
  edge_df <- rank_edges(compute_edge_pvalues(freq$edge_counts, Npop, method = "fisher",
                                             adjust_method = "none"))
  E <- nrow(edge_df)
  obs <- .bns$.observed_edge_deltas(freq$edge_counts, Npop, 1)
  key <- function(i, j) paste(i, j, sep = "-")
  map <- match(key(edge_df$node1, edge_df$node2), key(obs$indices[, 1], obs$indices[, 2]))
  X <- .bns$.graph_edge_matrix(populations, obs$indices)
  C_list <- .bns$.permuted_edge_counts(X, Npop, B)                 # same draws as the package
  dall <- .bns$.permuted_edge_deltas(C_list, Npop, 1)              # E x B, package order
  ## T before any removal, summed in the package order (as identify_critical_links())
  Tp0 <- colSums(dall); T0 <- sum(obs$deltas)
  dperm <- dall[map, , drop = FALSE]; rm(dall)                      # E x B, ranked order
  dobs <- obs$deltas[map]
  ## prefix sums of the removed contributions: row s + 1 = first s ranked edges.
  ## T after removing s edges is T0 - Po[s + 1] (observed) and Tp0 - Pp[s + 1, ]
  ## (permutations).
  Po <- c(0, cumsum(dobs))
  Pp <- rbind(0, apply(dperm, 2, cumsum))
  suffix_min <- function(v) rev(cummin(rev(v)))
  ## U = minimum Fisher p value of the remaining edges
  c1o <- colSums(X[seq_len(n1), , drop = FALSE])[map]
  ct  <- c1o + colSums(X[n1 + seq_len(n2), , drop = FALSE])[map]
  H <- fisher_table(n1, n2)
  pio <- H[cbind(ct + 1, c1o + 1)]
  pip <- matrix(H[cbind(rep(ct, B) + 1, as.vector(C_list[[1]][map, , drop = FALSE]) + 1)], E)
  Um <- rbind(cbind(suffix_min(pio), apply(pip, 2, suffix_min)), 1)
  if ("combined_simes" %in% variants) {
    ## permuted p values sorted within each permutation; ord = ranked position
    ord   <- apply(pip, 2, order)
    psort <- matrix(pip[cbind(as.vector(ord), rep(seq_len(B), each = E))], E)
    pio_s <- pio
    S_cache <- list()
    Svals <- function(s) {                      # observed and permuted S after removing s edges
      key <- as.character(s)
      if (!is.null(S_cache[[key]])) return(S_cache[[key]])
      m <- E - s
      so <- if (m > 0) { v <- sort(pio_s[(s + 1):E]); min(m * v / seq_len(m)) } else 1
      keep <- ord > s                           # edges still present, in sorted order
      r <- matrixStats::colCumsums(keep)        # rank among the remaining edges
      rat <- m * psort / r; rat[!keep] <- Inf
      sb <- if (m > 0) matrixStats::colMins(rat) else rep(1, B)
      S_cache[[key]] <<- c(so, sb); S_cache[[key]]
    }
  }
  rm(dperm, pip, C_list)
  ## Global test (Eq. pvalue of the paper): the observed sample is element j = 0 of
  ## a set of B + 1 values and p = #{k : T_k <= T_0} / (B + 1), never below 1 / (B + 1).
  ## Without ties among the T values this equals (1 + B * p_pkg) / (B + 1), where
  ## p_pkg = #{b : T_b < T_obs} / B is the p value of identify_critical_links()
  ## (BrainNetTest 0.2.2); the procedure therefore coincides with the package run
  ## with alpha' = (alpha * (B + 1) - 1) / B (checked in validate_methods.R).
  Tvals <- function(s) c(T0 - Po[s + 1], Tp0 - Pp[s + 1, ])         # T_0 (observed), T_1..T_B
  p_original <- function(s) { Tall <- Tvals(s); sum(Tall <= Tall[1]) / (B + 1) }
  ## Combined test (Eq. pvalue_comb of the paper). The observed sample is element
  ## j = 0 of a set of B + 1 values; for every j the global and local p values are
  ## p_j = #{k : stat_k <= stat_j} / (B + 1) (the sum includes k = j and k = 0),
  ## Q_j = min(global, local), and the combined p value is #{j : Q_j <= Q_0} / (B + 1),
  ## which is never smaller than 1 / (B + 1).
  p_combined <- function(s) {
    Tall <- Tvals(s)                                               # T_0 (observed), T_1..T_B
    Uall <- Um[s + 1, ]                                            # U_0 (observed), U_1..U_B
    Q <- pmin(rank(Tall, ties.method = "max"), rank(Uall, ties.method = "max")) / (B + 1)
    mean(Q <= Q[1])
  }
  ## Simes variant: kept with the earlier 1/B convention used for results_simes/
  ## in figura_aisladas (exploratory analysis, not used in the paper)
  p_simes <- function(s) {                                         # same, with S instead of U
    Tb <- Tp0 - Pp[s + 1, ]; Sv <- Svals(s); So <- Sv[1]; Sb <- Sv[-1]
    pg_o <- mean(Pp[s + 1, ] - Po[s + 1] > Tp0 - T0); pl_o <- mean(Sb <= So)   # 1/B convention
    pg_b <- (rank(Tb, ties.method = "min") - 1) / B
    pl_b <- rank(Sb, ties.method = "max") / B
    mean(pmin(pg_b, pl_b) <= min(pg_o, pl_o))
  }
  critical <- function(pfun) {
    det <- logical(nrow(ut)); p0 <- pfun(0)
    if (p0 <= alpha) {
      k <- 1L; while (k < E && pfun(k) <= alpha) k <- k + 1L       # first non-significant step
      i <- pmin(edge_df$node1[1:k], edge_df$node2[1:k]); j <- pmax(edge_df$node1[1:k], edge_df$node2[1:k])
      det[(j - 1) * (j - 2) / 2 + i] <- TRUE
    }
    attr(det, "global_p") <- p0
    det
  }
  ## Local test alone (variant "local"): U = min Fisher p value calibrated by the same
  ## permutations, i.e. the minP (Westfall-Young) global test, the max-type counterpart of T
  p_local <- function(s) { Uall <- Um[s + 1, ]; sum(Uall <= Uall[1]) / (B + 1) }
  fun <- list(original = p_original, combined = p_combined, combined_simes = p_simes, local = p_local)
  if (!is.null(path_alpha)) {
    ## p-value path: p[s + 1] = p value after removing the first s ranked edges,
    ## computed until it exceeds path_alpha (the largest alpha of interest). For any
    ## alpha <= path_alpha the critical set is the first k edges of `idx`, with
    ## k = 0 if p[1] > alpha and otherwise k = first s >= 1 with p[s + 1] > alpha
    ## (the same rule as critical()).
    i <- pmin(edge_df$node1, edge_df$node2); j <- pmax(edge_df$node1, edge_df$node2)
    idx <- (j - 1) * (j - 2) / 2 + i
    path <- function(pfun) { pv <- pfun(0); s <- 0L
      if (pv[1] <= path_alpha) repeat { s <- s + 1L; if (s >= E) break
        pv <- c(pv, pfun(s)); if (pv[length(pv)] > path_alpha) break }
      pv }
    return(c(list(idx = idx), lapply(fun[variants], path)))
  }
  lapply(fun[variants], critical)
}

## critical-set size for each alpha from a p-value path (see run_bnt_both)
k_from_path <- function(pv, alphas) vapply(alphas, function(a) {
  if (pv[1] > a) return(0L)
  w <- which(pv[-1] > a); if (length(w)) w[1] else length(pv) }, integer(1))
