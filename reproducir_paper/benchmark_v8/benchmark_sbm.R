###########################################################################
## benchmark_sbm.R
##
## Companion replication script for:
##   "BrainNetTest: An R Package for Identifying Critical Edges
##    in Brain Network Population Comparisons"
##   Maximiliano Martino and Daniel Fraiman, Journal of Statistical Software
##
## This script is the single source of truth for the performance benchmark
## reported in Section 6 (Tables 2, 3 and 4).  It compares the optimised
## `identify_critical_links()` against the unexported naive reference
## implementation `identify_critical_links_naive()` on a scaled version of
## the five-community stochastic block model of Section 4.3.1.
##
## It is sourced by article.R (the Section 6 block) and can also be run standalone:
##   Rscript benchmark_sbm.R
##
## OUTPUTS (written to JSS_paper/results/)
##   benchmark_sbm_results.csv   one row per (p, n, replicate)
##   benchmark_sbm_summary.csv   one row per (p, n): the three paper tables
##
## RUNTIME
##   Roughly 10-25 minutes with the default grid.  The optimised runs are
##   cheap; almost all of the cost is the naive baseline.  A full naive run
##   is infeasible for the larger configurations (tens of hours for a single
##   replicate at p = 256, n = 200), so naive cost is measured exactly when
##   it fits inside NAIVE_TIME_BUDGET and extrapolated from one timed
##   iteration otherwise.  Extrapolated entries are flagged in the output.
##
## REQUIREMENTS
##   R >= 4.0.0 and the BrainNetTest package that this manuscript documents
##   (the release exporting `identify_critical_links()`).
###########################################################################

suppressPackageStartupMessages(library("BrainNetTest"))

if (!exists("identify_critical_links_naive",
            envir = asNamespace("BrainNetTest"))) {
  stop("This script needs the BrainNetTest release that provides ",
       "identify_critical_links_naive(); the loaded version ",
       packageVersion("BrainNetTest"), " does not.")
}
naive_fun <- get("identify_critical_links_naive",
                 envir = asNamespace("BrainNetTest"))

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
## Reduce P_GRID / N_GRID / N_SIMS / B_PERM to shorten the runtime.  Each
## setting is only assigned if it is not already defined, so article_quick.R
## can supply a smaller grid before sourcing this file.

if (!exists("P_GRID"))      P_GRID      <- c(32, 64, 128, 256)  # nodes
if (!exists("N_GRID"))      N_GRID      <- c(50, 100, 200)      # graphs/group
if (!exists("N_SIMS"))      N_SIMS      <- 10                   # replicates
if (!exists("B_PERM"))      B_PERM      <- 1000                 # permutations
if (!exists("ALPHA"))       ALPHA       <- 0.05
if (!exists("BATCH_SIZE"))  BATCH_SIZE  <- 1
if (!exists("A_CONST"))     A_CONST     <- 1
if (!exists("MASTER_SEED")) MASTER_SEED <- 20260908

## Above this wall-clock budget the naive baseline is extrapolated from a
## single timed iteration instead of being run to completion.
if (!exists("NAIVE_TIME_BUDGET")) NAIVE_TIME_BUDGET <- 60
## version 8: TRUE skips the naive baseline (only TPR / FPR of the optimized procedure)
if (!exists("ACCURACY_ONLY")) ACCURACY_ONLY <- TRUE

## Community layout of Section 4.3.1: F, C, LT, RT, O at p = 64.
BASE_SIZES  <- c(15, 10, 12, 12, 15)
Q_IN        <- 0.70                  # within-community, both groups
Q_IN_FRONT  <- 0.40                  # within-frontal, patient group only
Q_OUT       <- 0.05                  # between-community
INTRA_VAR   <- 0    # version 8: no per-graph variation (was 0.02)
INTER_VAR   <- 0    # version 8: no per-graph variation (was 0.01)

## -- Helpers --------------------------------------------------------------

## Scale BASE_SIZES to p nodes by largest-remainder apportionment, so the
## community proportions are preserved and the sizes sum exactly to p.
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

## Upper-triangular edge list and the planted ground truth (intra-frontal
## edges, i.e. both endpoints in community 1).
edge_index <- function(p, sizes) {
  ut   <- which(upper.tri(matrix(0, p, p)), arr.ind = TRUE)
  comm <- rep(seq_along(sizes), times = sizes)
  list(ut = ut,
       truth = comm[ut[, 1]] == 1 & comm[ut[, 2]] == 1)
}

make_populations <- function(p, n, seed) {
  sizes <- scale_community_sizes(p)
  control <- generate_category_graphs(
    n_graphs = n, n_nodes = p, n_communities = length(sizes),
    community_sizes = sizes,
    base_intra_prob = rep(Q_IN, length(sizes)),
    base_inter_prob = Q_OUT,
    intra_prob_variation = INTRA_VAR, inter_prob_variation = INTER_VAR,
    seed = seed)
  patient <- generate_category_graphs(
    n_graphs = n, n_nodes = p, n_communities = length(sizes),
    community_sizes = sizes,
    base_intra_prob = c(Q_IN_FRONT, rep(Q_IN, length(sizes) - 1)),
    base_inter_prob = Q_OUT,
    intra_prob_variation = INTRA_VAR, inter_prob_variation = INTER_VAR,
    seed = seed + 500000L)
  list(Control = control, Patient = patient)
}

## TPR / FPR of the returned critical set against the planted ground truth.
classification_rates <- function(critical_edges, idx) {
  detected <- logical(nrow(idx$ut))
  if (!is.null(critical_edges) && nrow(critical_edges) > 0) {
    key <- paste(pmin(critical_edges$node1, critical_edges$node2),
                 pmax(critical_edges$node1, critical_edges$node2))
    detected <- paste(idx$ut[, 1], idx$ut[, 2]) %in% key
  }
  c(tpr = sum(detected &  idx$truth) / max(sum( idx$truth), 1),
    fpr = sum(detected & !idx$truth) / max(sum(!idx$truth), 1))
}

## Time exactly one iteration of the naive inner loop: physically remove
## `BATCH_SIZE` edges from every graph, then rebuild the permutation null
## from scratch.  This mirrors identify_critical_links_naive() step for step.
time_one_naive_iteration <- function(populations, edges) {
  Npop <- vapply(populations, length, integer(1))
  n    <- sum(Npop)
  cumN <- c(0L, cumsum(Npop))

  start <- proc.time()[["elapsed"]]

  for (r in seq_len(min(BATCH_SIZE, nrow(edges)))) {
    i <- edges$node1[r]; j <- edges$node2[r]
    for (k in seq_along(populations))
      for (g in seq_len(Npop[k])) {
        populations[[k]][[g]][i, j] <- 0
        populations[[k]][[g]][j, i] <- 0
      }
  }

  compute_test_statistic(populations, a = A_CONST)
  pooled <- unlist(populations, recursive = FALSE)
  for (b in seq_len(B_PERM)) {
    perm <- sample.int(n)
    pp <- lapply(seq_along(Npop),
                 function(k) pooled[perm[(cumN[k] + 1L):cumN[k + 1L]]])
    names(pp) <- names(populations)
    compute_test_statistic(pp, a = A_CONST)
  }

  proc.time()[["elapsed"]] - start
}

## -- Benchmark ------------------------------------------------------------

rows <- list()

cat("benchmark_sbm.R --", format(Sys.time()), "\n")
cat(sprintf("grid: p in {%s}, n in {%s}, %d replicates, B = %d\n\n",
            paste(P_GRID, collapse = ", "),
            paste(N_GRID, collapse = ", "), N_SIMS, B_PERM))

for (p in P_GRID) {
  sizes <- scale_community_sizes(p)
  idx   <- edge_index(p, sizes)
  for (n in N_GRID) {

    opt_time <- numeric(N_SIMS)
    tpr      <- numeric(N_SIMS)
    fpr      <- numeric(N_SIMS)
    k_removed <- integer(N_SIMS)
    naive_time <- NA_real_
    naive_exact <- NA

    for (s in seq_len(N_SIMS)) {
      seed <- MASTER_SEED + 1000L * s + p + n
      pops <- make_populations(p, n, seed)

      t0  <- proc.time()[["elapsed"]]
      res <- identify_critical_links(pops, alpha = ALPHA, method = "fisher",
                                     adjust_method = "none",
                                     batch_size = BATCH_SIZE,
                                     n_permutations = B_PERM,
                                     a = A_CONST, seed = seed)
      opt_time[s] <- proc.time()[["elapsed"]] - t0

      k_removed[s] <- if (is.null(res$critical_edges)) 0L
                      else nrow(res$critical_edges)
      rates  <- classification_rates(res$critical_edges, idx)
      tpr[s] <- rates[["tpr"]]
      fpr[s] <- rates[["fpr"]]

      ## Naive baseline: measured once per configuration, on the first
      ## replicate, because a full naive run costs hours at large (p, n).
      if (s == 1L && !ACCURACY_ONLY) {
        ranked <- rank_edges(compute_edge_pvalues(
          compute_edge_frequencies(pops)$edge_counts,
          vapply(pops, length, integer(1)), method = "fisher",
          adjust_method = "none"))
        t_iter    <- time_one_naive_iteration(pops, ranked)
        projected <- t_iter * (k_removed[s] + 1L)

        if (projected <= NAIVE_TIME_BUDGET) {
          t0 <- proc.time()[["elapsed"]]
          naive_fun(pops, alpha = ALPHA, method = "fisher",
                    adjust_method = "none", batch_size = BATCH_SIZE,
                    n_permutations = B_PERM, a = A_CONST, seed = seed)
          naive_time  <- proc.time()[["elapsed"]] - t0
          naive_exact <- TRUE
        } else {
          naive_time  <- projected
          naive_exact <- FALSE
        }
        cat(sprintf("  p=%3d n=%3d |E|=%6d  naive/iter %8.2fs  %s\n",
                    p, n, nrow(idx$ut), t_iter,
                    if (isTRUE(naive_exact)) "measured" else "extrapolated"))
        flush.console()
      }
    }

    ## Re-scale the extrapolation to the mean number of removed edges so the
    ## speedup compares like with like against the mean optimised time.
    if (isFALSE(naive_exact))
      naive_time <- naive_time / (k_removed[1] + 1L) * (mean(k_removed) + 1)

    rows[[length(rows) + 1L]] <- data.frame(
      n_nodes = p, n_per_group = n, n_edges = nrow(idx$ut),
      n_truth_edges = sum(idx$truth), replicate = seq_len(N_SIMS),
      optimized_seconds = opt_time, k_removed = k_removed,
      tpr = tpr, fpr = fpr,
      naive_seconds = naive_time, naive_exact = naive_exact,
      stringsAsFactors = FALSE)

    cat(sprintf("  p=%3d n=%3d  opt %6.2fs  naive %10.1fs  speedup %9.0fx  TPR %.3f  FPR %.5f\n",
                p, n, mean(opt_time), naive_time,
                naive_time / mean(opt_time), mean(tpr), mean(fpr)))
    flush.console()
  }
}

results <- do.call(rbind, rows)
write.csv(results, res_path("benchmark_sbm_results.csv"), row.names = FALSE)

## -- Summary tables -------------------------------------------------------

agg <- do.call(rbind, lapply(split(results,
    list(results$n_nodes, results$n_per_group), drop = TRUE), function(d)
  data.frame(n_nodes = d$n_nodes[1], n_per_group = d$n_per_group[1],
             n_edges = d$n_edges[1], n_truth_edges = d$n_truth_edges[1],
             mean_optimized_seconds = mean(d$optimized_seconds),
             sd_optimized_seconds   = stats::sd(d$optimized_seconds),
             naive_seconds          = d$naive_seconds[1],
             naive_exact            = d$naive_exact[1],
             speedup = d$naive_seconds[1] / mean(d$optimized_seconds),
             mean_k_removed = mean(d$k_removed),
             mean_tpr = mean(d$tpr), mean_fpr = mean(d$fpr),
             max_fpr  = max(d$fpr),
             stringsAsFactors = FALSE)))
agg <- agg[order(agg$n_nodes, agg$n_per_group), ]
rownames(agg) <- NULL
write.csv(agg, res_path("benchmark_sbm_summary.csv"), row.names = FALSE)

wide <- function(value, fmt) {
  m <- matrix(NA_character_, length(P_GRID), length(N_GRID),
              dimnames = list(P_GRID, N_GRID))
  for (r in seq_len(nrow(agg)))
    m[as.character(agg$n_nodes[r]), as.character(agg$n_per_group[r])] <-
      sprintf(fmt, value[r])
  m
}

cat("\n== Table: mean optimised execution time (seconds) ==\n")
print(wide(agg$mean_optimized_seconds, "%.2f"), quote = FALSE)

cat("\n== Table: speedup (naive / optimised); * = extrapolated ==\n")
sp <- wide(agg$speedup, "%.0f")
for (r in seq_len(nrow(agg)))
  if (isFALSE(agg$naive_exact[r]))
    sp[as.character(agg$n_nodes[r]), as.character(agg$n_per_group[r])] <-
      paste0(sp[as.character(agg$n_nodes[r]),
                as.character(agg$n_per_group[r])], "*")
print(sp, quote = FALSE)

cat("\n== Table: mean TPR / mean FPR ==\n")
tf <- wide(agg$mean_tpr, "%.2f")
for (r in seq_len(nrow(agg)))
  tf[as.character(agg$n_nodes[r]), as.character(agg$n_per_group[r])] <-
    sprintf("%.2f / %.5f", agg$mean_tpr[r], agg$mean_fpr[r])
print(tf, quote = FALSE)

cat("\nWrote", res_path("benchmark_sbm_results.csv"), "and",
    res_path("benchmark_sbm_summary.csv"), "\n")
cat("finished", format(Sys.time()), "\n")
