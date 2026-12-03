## Run from the reproduction directory: Rscript tables/make_tables.R
## Optional arguments: output Markdown path, then new per-replicate timing records.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) stop("Usage: Rscript tables/make_tables.R [output.md [timing-replicates.csv]]")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
tables <- dirname(normalizePath(script))
root <- dirname(tables)
out <- if (length(args)) args[1] else file.path(tables, "paper_tables.md")
timing_file <- if (length(args) == 2L) args[2] else file.path(root, "benchmark_tiempos/archived/benchmark_sbm_results.csv")
raw_times <- read.csv(timing_file)
stopifnot(all(is.finite(raw_times$optimized_seconds)), all(is.finite(raw_times$naive_seconds)),
          is.logical(raw_times$naive_exact), !anyNA(raw_times$naive_exact),
          all(raw_times$replicate %in% 1:10), !anyDuplicated(raw_times[c("n_nodes", "n_per_group", "replicate")]),
          all(table(raw_times$n_nodes, raw_times$n_per_group) == 10L))
configurations <- split(raw_times, list(raw_times$n_nodes, raw_times$n_per_group), drop = TRUE)
times <- do.call(rbind, lapply(configurations, function(x) {
  stopifnot(length(unique(x$naive_seconds)) == 1L, length(unique(x$naive_exact)) == 1L)
  elapsed <- mean(x$optimized_seconds)
  data.frame(n_nodes = x$n_nodes[1], n_per_group = x$n_per_group[1],
             mean_optimized_seconds = elapsed, speedup = x$naive_seconds[1] / elapsed,
             naive_exact = x$naive_exact[1])
}))

markdown_table <- function(headings, rows) {
  line <- function(row) paste0("| ", paste(row, collapse = " | "), " |")
  c(line(headings), line(rep("---", length(headings))), apply(as.matrix(rows), 1, line), "")
}

## Table 1, S2 and S3 share the same (N, n) grid. The source timing script
## uses the ratio of the naive seconds to the unrounded mean optimized time.
wide_table <- function(frame, values) {
  nodes <- c(32L, 64L, 128L, 256L)
  samples <- c(50L, 100L, 200L)
  keys <- paste(frame$n_nodes, frame$n_per_group)
  index <- outer(nodes, samples, paste)
  stopifnot(length(keys) == length(index), setequal(keys, index))
  rows <- cbind(nodes, matrix(values[match(index, keys)], nrow = length(nodes)))
  markdown_table(c("Nodes", paste("n =", samples)), rows)
}
stopifnot(all(is.finite(times$speedup)))
seconds <- sprintf("%.2f", times$mean_optimized_seconds)
speedup <- paste0(formatC(round(times$speedup), format = "d", big.mark = ","), "×",
                  ifelse(times$naive_exact, "", "\\*"))

## Table 2. Count endpoints in each inferred critical set. Tied degrees
## retain atlas order. Empty cells allow each network to have its own length.
regions <- function(network) {
  f <- file.path(root, "analisis_ABIDE/results", paste0("abide_", network, ".rds"))
  fit <- readRDS(f)
  n <- length(fit$regions)
  pairs <- which(upper.tri(matrix(FALSE, n, n)), arr.ind = TRUE)
  critical <- fit$bnt$combined$critical
  stopifnot(all(critical %in% seq_len(nrow(pairs))), !anyDuplicated(critical))
  degree <- tabulate(pairs[critical, , drop = FALSE], nbins = n)
  keep <- order(-degree, seq_len(n))
  keep <- keep[degree[keep] >= 8L]
  data.frame(region = fit$regions[keep], degree = degree[keep])
}
pos <- regions("pos")
neg <- regions("neg")
row_index <- seq_len(max(nrow(pos), nrow(neg)))
regions_side_by_side <- cbind(pos[row_index, ], neg[row_index, ])
regions_side_by_side[is.na(regions_side_by_side)] <- ""

## S1 is the paper's descriptive reference. Check the names and method
## registration against the shipped study package without installing it.
api <- read.csv(file.path(tables, "function_reference.csv"), fileEncoding = "UTF-8")
package_dir <- tempfile("BrainNetTest-table-S1-")
dir.create(package_dir)
member <- "BrainNetTest/NAMESPACE"
untar(file.path(root, "paquete/BrainNetTest_0.3.0.tar.gz"), files = member, exdir = package_dir)
namespace <- readLines(file.path(package_dir, member))
unlink(package_dir, recursive = TRUE)
ordinary <- !nzchar(api$method_class)
exports <- sprintf("export(%s)", api$object[ordinary])
methods <- sprintf("S3method(%s,%s)", api$object[!ordinary], api$method_class[!ordinary])
stopifnot(setequal(exports, grep("^export\\(", namespace, value = TRUE)), all(methods %in% namespace))
api_rows <- cbind(sprintf("`%s()`", api$object), ifelse(ordinary, "—", api$method_class), api$description)

## S4. The final two large-network inputs use different algorithms. Use
## results_b for n = 100 and the bounded-memory run only for n = 200.
columns <- c("n_nodes", "n_per_group", "replicate", "tpr", "fpr")
files <- c("results_a/benchmark_sbm_results.csv", "results_b/benchmark_sbm_results.csv",
           "results_lowmem/benchmark_N256_n200.csv")
replicates <- do.call(rbind, lapply(file.path(root, "benchmark_v8", files), function(f) read.csv(f)[columns]))
stopifnot(all(replicates$replicate %in% 1:10), !anyDuplicated(replicates[columns[1:3]]),
          all(table(replicates$n_nodes, replicates$n_per_group) == 10L),
          all(is.finite(replicates$tpr)), all(is.finite(replicates$fpr)))
accuracy <- aggregate(cbind(tpr, fpr) ~ n_nodes + n_per_group, data = replicates, FUN = mean)
fpr <- ifelse(accuracy$fpr > 0 & accuracy$fpr < 0.001, "<0.001", sprintf("%.3f", accuracy$fpr))

source_line <- if (length(args) == 2L) {
  "Timing cells in this rendering use the supplied local replicate timings."
} else {
  "Timing cells use the 120 archived replicate timings from the study."
}
report <- c("# Paper tables", "", source_line, "",
  "## Table 1. Optimized execution time in seconds and speedup", "",
  wide_table(times, sprintf("%s (%s)", seconds, speedup)),
  "An asterisk marks a naive runtime estimated from a single iteration. The other speedups use an end-to-end naive run.", "",
  "## Table 2. Regions with at least eight critical edges", "",
  markdown_table(c("Largest correlations", "Critical edges", "Smallest correlations", "Critical edges"), regions_side_by_side),
  "## Table S1. BrainNetTest functions and methods", "",
  markdown_table(c("Function", "S3 class", "Description"), api_rows),
  "## Table S2. Mean optimized execution time in seconds", "",
  wide_table(times, seconds),
  "## Table S3. Speedup relative to the naive implementation", "",
  wide_table(times, speedup),
  "Asterisks have the same meaning as in Table 1.", "",
  "## Table S4. Mean true-positive rate / mean false-positive rate", "",
  wide_table(accuracy, sprintf("%.2f / %s", accuracy$tpr, fpr)))
# The table renderer appends a paragraph break after each table.
writeLines(enc2utf8(head(report, -1L)), out, useBytes = TRUE)
message("Wrote ", normalizePath(out))
