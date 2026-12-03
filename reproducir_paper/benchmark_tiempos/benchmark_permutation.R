###########################################################################
## benchmark_permutation.R
##
## Companion replication script for:
##   "BrainNetTest: An R Package for Identifying Critical Edges
##    in Brain Network Population Comparisons"
##   Maximiliano Martino and Daniel Fraiman, Journal of Statistical Software
##
## Source of truth for Appendix B.2 ("Vectorised permutation via matrix
## algebra").  It isolates Phase 1 of the algorithm -- building the
## |E| x B matrix of edge-wise contributions Delta_{b,e} over B permutation
## replicates -- and compares the two formulations described there:
##
##   sequential   for each replicate b: permute the group labels, sum the
##                adjacency matrices within each permuted group with
##                Reduce("+", .), extract the upper triangle, evaluate
##                Equation 12 for that column.
##
##   vectorised   build the graph-edge matrix X (n x |E|) and the
##                permutation indicator matrices W^(k) (n x B) once, obtain
##                all edge counts as C_k = crossprod(X, W^(k)) in a single
##                BLAS call per population, then evaluate Equation 12 as
##                element-wise arithmetic on |E| x B matrices.
##
## Both paths are driven by the *same* permutations, so the script also
## checks the equivalence asserted in Appendix B.2: the two Delta matrices
## must agree to within floating-point tolerance.
##
## OUTPUT (written to JSS_paper/results/)
##   benchmark_permutation.csv
##
## RUNTIME
##   A couple of minutes.  The sequential path is the bottleneck, so B and
##   the per-group sample size are deliberately smaller than in Section 6;
##   both formulations are linear in B, and the script reports two values of
##   B to show that the ratio is insensitive to it.
##
## BLAS NOTE
##   The vectorised path dispatches to the BLAS that R is linked against.
##   Re-run under different thread counts to see the effect, e.g.
##     OPENBLAS_NUM_THREADS=1 Rscript benchmark_permutation.R
##   The active BLAS and thread setting are recorded in the output.
###########################################################################

suppressPackageStartupMessages(library("BrainNetTest"))

## -- Output locations -----------------------------------------------------
## article.R defines these before sourcing this file; they are set up here as
## well so that the script also runs on its own.  Output lands next to the
## manuscript when it can be found (so the script works from JSS_paper/ or
## JSS_paper/replication/), and in the working directory otherwise.

if (!exists("paper_root")) {
  paper_root <- local({
    for (up in c(".", "..", "../..")) {
      if (file.exists(file.path(up, "article.tex")))
        return(normalizePath(up))
    }
    message("Manuscript not found nearby; writing output to ",
            normalizePath("."))
    normalizePath(".")
  })
}
if (!exists("fig_path"))
  fig_path <- function(...) file.path(paper_root, "figures", ...)
if (!exists("res_path"))
  res_path <- function(...) file.path(paper_root, "results", ...)
dir.create(fig_path(), showWarnings = FALSE, recursive = TRUE)
dir.create(res_path(), showWarnings = FALSE, recursive = TRUE)

## -- Configuration --------------------------------------------------------
## Each setting is only assigned if it is not already defined, so
## article_quick.R can supply a smaller grid before sourcing this file.

if (!exists("PERM_P_GRID")) PERM_P_GRID <- c(32, 64, 128, 256)
if (!exists("PERM_B_GRID")) PERM_B_GRID <- c(100, 200)
if (!exists("N_PER_GROUP")) N_PER_GROUP <- 50
if (!exists("REPS"))        REPS        <- 3
if (!exists("A_CONST"))     A_CONST     <- 1
if (!exists("MASTER_SEED")) MASTER_SEED <- 20260908

BASE_SIZES <- c(15, 10, 12, 12, 15)
Q_IN       <- 0.70
Q_IN_FRONT <- 0.40
Q_OUT      <- 0.05

scale_community_sizes <- function(p, base = BASE_SIZES) {
  raw   <- p * base / sum(base)
  sizes <- floor(raw)
  short <- p - sum(sizes)
  if (short > 0) {
    take <- order(raw - sizes, decreasing = TRUE)[seq_len(short)]
    sizes[take] <- sizes[take] + 1
  }
  sizes
}

make_populations <- function(p, n, seed) {
  sizes <- scale_community_sizes(p)
  list(
    Control = generate_category_graphs(
      n_graphs = n, n_nodes = p, n_communities = length(sizes),
      community_sizes = sizes, base_intra_prob = rep(Q_IN, length(sizes)),
      base_inter_prob = Q_OUT, intra_prob_variation = 0.02,
      inter_prob_variation = 0.01, seed = seed),
    Patient = generate_category_graphs(
      n_graphs = n, n_nodes = p, n_communities = length(sizes),
      community_sizes = sizes,
      base_intra_prob = c(Q_IN_FRONT, rep(Q_IN, length(sizes) - 1)),
      base_inter_prob = Q_OUT, intra_prob_variation = 0.02,
      inter_prob_variation = 0.01, seed = seed + 500000L))
}

## Equation 12 of the manuscript, evaluated from edge counts.  `counts` is a
## list of m matrices (or vectors) of per-population edge counts.
delta_from_counts <- function(counts, Npop, a = A_CONST) {
  m <- length(Npop)
  n <- sum(Npop)
  p_pooled <- Reduce(`+`, counts) / n
  out <- 0
  for (k in seq_len(m)) {
    p_k <- counts[[k]] / Npop[k]
    d_k <- 2 * p_k * (1 - p_k)
    D_k <- p_k + p_pooled - 2 * p_k * p_pooled
    w_intra <- sqrt(Npop[k]) * Npop[k] / (Npop[k] - 1)
    w_glob  <- sqrt(Npop[k]) * n / (n - 1)
    out <- out + (w_intra * d_k - w_glob * D_k)
  }
  sqrt(m) / a * out
}

## -- The two formulations -------------------------------------------------

## Sequential: one interpreted iteration per replicate.
delta_sequential <- function(pooled, perms, Npop, ut) {
  m <- length(Npop)
  B <- ncol(perms)
  cumN <- c(0L, cumsum(Npop))
  out <- matrix(NA_real_, length(which(ut)), B)
  for (b in seq_len(B)) {
    idx <- perms[, b]
    counts <- lapply(seq_len(m), function(k) {
      grp <- pooled[idx[(cumN[k] + 1L):cumN[k + 1L]]]
      Reduce(`+`, grp)[ut]
    })
    out[, b] <- delta_from_counts(counts, Npop)
  }
  out
}

## Vectorised: m BLAS calls total.
delta_vectorised <- function(pooled, perms, Npop, ut) {
  m <- length(Npop)
  B <- ncol(perms)
  n <- sum(Npop)
  cumN <- c(0L, cumsum(Npop))

  X <- vapply(pooled, function(g) as.numeric(g[ut]), numeric(sum(ut)))
  X <- t(X)                                     # n x |E|

  counts <- lapply(seq_len(m), function(k) {
    W <- matrix(0, n, B)
    rows <- perms[(cumN[k] + 1L):cumN[k + 1L], , drop = FALSE]
    W[cbind(as.vector(rows), rep(seq_len(B), each = nrow(rows)))] <- 1
    crossprod(X, W)                             # |E| x B
  })
  delta_from_counts(counts, Npop)
}

## Reliable timing: repeat the call until at least `min_seconds` of work has
## accumulated, report per-call time, and keep the best of `reps` rounds.
## Without this the smallest configurations sit at clock resolution.
timed <- function(fun, min_seconds = 0.25, reps = REPS) {
  best <- Inf
  for (r in seq_len(reps)) {
    calls <- 0L
    t0 <- proc.time()[["elapsed"]]
    repeat {
      fun()
      calls   <- calls + 1L
      elapsed <- proc.time()[["elapsed"]] - t0
      if (elapsed >= min_seconds) break
    }
    best <- min(best, elapsed / calls)
  }
  best
}

## -- Run ------------------------------------------------------------------

blas <- sessionInfo()$BLAS
threads <- Sys.getenv("OPENBLAS_NUM_THREADS", unset = "default")

cat("benchmark_permutation.R --", format(Sys.time()), "\n")
cat("BLAS:", blas, "\n")
cat("OPENBLAS_NUM_THREADS:", threads, "\n\n")

rows <- list()
for (p in PERM_P_GRID) {
  pops   <- make_populations(p, N_PER_GROUP, MASTER_SEED + p)
  Npop   <- vapply(pops, length, integer(1))
  n      <- sum(Npop)
  pooled <- unlist(pops, recursive = FALSE)
  ut     <- upper.tri(matrix(0, p, p))

  for (B in PERM_B_GRID) {
    set.seed(MASTER_SEED + p + B)
    perms <- replicate(B, sample.int(n))

    ## correctness first: identical Delta matrices from the same permutations
    d_seq <- delta_sequential(pooled, perms, Npop, ut)
    d_vec <- delta_vectorised(pooled, perms, Npop, ut)
    max_abs_diff <- max(abs(d_seq - d_vec))
    agree <- isTRUE(all.equal(d_seq, d_vec, tolerance = 1e-10))

    t_seq <- timed(function() delta_sequential(pooled, perms, Npop, ut))
    t_vec <- timed(function() delta_vectorised(pooled, perms, Npop, ut))

    rows[[length(rows) + 1L]] <- data.frame(
      n_nodes = p, n_edges = sum(ut), n_per_group = N_PER_GROUP,
      n_permutations = B, reps = REPS,
      sequential_seconds = t_seq, vectorised_seconds = t_vec,
      speedup = t_seq / t_vec,
      identical_delta = agree, max_abs_diff = max_abs_diff,
      blas = blas, openblas_num_threads = threads,
      stringsAsFactors = FALSE)

    cat(sprintf("  p=%3d |E|=%6d B=%4d  sequential %7.3fs  vectorised %7.3fs  speedup %5.2fx  identical %s (max |diff| %.2e)\n",
                p, sum(ut), B, t_seq, t_vec, t_seq / t_vec, agree,
                max_abs_diff))
    flush.console()
  }
}

results <- do.call(rbind, rows)
write.csv(results, res_path("benchmark_permutation.csv"), row.names = FALSE)

cat(sprintf("\nspeedup range: %.2fx -- %.2fx\n",
            min(results$speedup), max(results$speedup)))
cat("all formulations numerically identical:",
    all(results$identical_delta), "\n")
cat("Wrote", res_path("benchmark_permutation.csv"), "\n")
cat("finished", format(Sys.time()), "\n")
