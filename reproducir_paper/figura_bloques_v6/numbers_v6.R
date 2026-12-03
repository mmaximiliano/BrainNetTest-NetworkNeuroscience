## numbers_v6.R -- numbers quoted in the text (version 6, block model without
## per-graph variation). Usage: Rscript numbers_v6.R > numbers_v6.txt
source("methods.R")
cat("== Example 2 (0.40): mean (sd) TPR and FDR\n")
m <- read.csv("results_ident/blocks_0.40/metrics.csv")
print(do.call(rbind, lapply(split(m, m$method), function(z) data.frame(method = z$method[1], tpr = mean(z$tpr), tpr_sd = sd(z$tpr),
  fdr = mean(z$fdp), n_det = mean(z$n_detected), false = mean(z$false_pos)))), digits = 3, row.names = FALSE)
det <- readRDS("results_ident/blocks_0.40/detections.rds"); meta <- readRDS("results_ident/blocks_0.40/meta.rds"); tr <- meta$truth
f <- rowMeans(det[["BrainNetTest combined"]])
cat("heatmap: min detection of altered edges", min(f[tr]), "; mean outside", mean(f[!tr]), "; max count outside", max(rowSums(det[["BrainNetTest combined"]])[!tr]), "\n")
nb <- det[["NBS p<0.01"]]; fr <- meta$regions[meta$ut[, 1]] == "Frontal" | meta$regions[meta$ut[, 2]] == "Frontal"
cat("NBS p<0.01: false edges touching a frontal node", sum(nb & !tr & fr) / sum(nb & !tr), "; BNT comb", sum(det[["BrainNetTest combined"]] & !tr & fr) / sum(det[["BrainNetTest combined"]] & !tr), "; unaltered touching frontal", mean(fr[!tr]), "\n")
cat("\n== weaker effects, alpha = 0.05 and 0.01 (combined), FDR\n")
for (e in c(0.50, 0.55, 0.60)) { r <- readRDS(sprintf("results_ident/blocks_%.2f/curves_raw.rds", e)); t <- readRDS(sprintf("results_ident/blocks_%.2f/meta.rds", e))$truth
  ev <- function(a) { x <- sapply(r$paths, function(P) { k <- k_from_path(P$combined, a); d <- P$idx[seq_len(k)]; c(sum(t[d]) / sum(t), if (k) mean(!t[d]) else 0) }); rowMeans(x) }
  cat(e, "a=0.05 tpr/fdr", round(ev(0.05), 3), " a=0.01", round(ev(0.01), 3), "\n") }
cat("\n== matched FDR\n"); print(read.csv("matched_fdr.csv"), digits = 3)
if (file.exists("results_null/blocks_0.70/curves_raw.rds")) {
  cat("\n== null (identification runs)\n"); r <- readRDS("results_null/blocks_0.70/curves_raw.rds"); S <- length(r$paths); cat("n =", S, "\n")
  for (v in c("original", "combined")) for (a in c(0.05, 0.01)) { k <- sapply(r$paths, function(P) k_from_path(P[[v]], a)); cat(v, a, "FWER", mean(k > 0), "edges if error", mean(k[k > 0]), "\n") }
  for (q in c(0.05)) { k <- colSums(apply(r$pvals, 2, p.adjust, method = "BH") < q); cat("BH", q, mean(k > 0), mean(k[k > 0]), "\n") }
  for (n in names(r$nbs)) { k <- colSums(r$nbs[[n]]); cat(n, mean(k > 0), if (any(k > 0)) mean(k[k > 0]) else NA, "\n") }
}
