## =============================================================================
## methods.R -- Competing procedures for localizing group differences in
## populations of binary brain networks.
##
##   1. BrainNetTest::identify_critical_links()   (the proposed method)
##   2. Network-Based Statistic (NBS; Zalesky, Fornito & Bullmore, 2010)
##   3. Mass-univariate Fisher tests + Benjamini-Hochberg FDR
##   4. Mass-univariate Fisher tests + Bonferroni (FWER)
##
## All methods receive the same `populations` object (named list of two lists
## of binary symmetric adjacency matrices) and return a logical vector over
## the upper-triangular edges (column-major order of upper.tri()).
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
## 1. BrainNetTest
## -----------------------------------------------------------------------------
run_bnt <- function(populations, alpha = 0.05, B = 1000, seed = NULL) {
  p   <- nrow(populations[[1]][[1]])
  ut  <- edge_index(p)
  res <- identify_critical_links(populations, alpha = alpha, method = "fisher",
                                 adjust_method = "none", batch_size = 1,
                                 n_permutations = B, seed = seed)
  det <- logical(nrow(ut))
  ce  <- res$critical_edges
  if (!is.null(ce) && nrow(ce) > 0) {
    i <- pmin(ce$node1, ce$node2); j <- pmax(ce$node1, ce$node2)
    ## column-major upper-triangular position of (i, j), i < j
    pos <- (j - 1) * (j - 2) / 2 + i
    det[pos] <- TRUE
  }
  det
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
run_bonf <- function(pvals, alpha = 0.05) p.adjust(pvals, "bonferroni") < alpha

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
## Evaluation
## -----------------------------------------------------------------------------
score <- function(det, truth) {
  tp <- sum(det & truth); fp <- sum(det & !truth)
  data.frame(
    n_detected = sum(det),
    tpr = if (sum(truth) > 0) tp / sum(truth) else NA_real_,
    fpr = fp / sum(!truth),
    fdp = if (sum(det) > 0) fp / sum(det) else 0,   # false discovery proportion
    any_fp = as.integer(fp > 0))
}
