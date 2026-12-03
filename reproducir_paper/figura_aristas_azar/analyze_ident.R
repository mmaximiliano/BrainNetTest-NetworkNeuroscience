## =============================================================================
## analyze_ident.R -- from results_ident/K<K>_P<P1>/curves_raw.rds:
##   metrics.csv      one row per simulation and method, default settings:
##                    BrainNetTest original and combined (alpha = 0.05), Fisher + BH
##                    ("FDR", q = 0.05), NBS p < 0.05 / 0.01 / 0.001
##   summary.csv      mean TPR and FDR (FDP = 0 when nothing is declared) with standard
##                    errors, and the FDP among data sets with some declaration
##   components.csv   structure of the altered edges: number of components, largest
##                    component (edges), share of altered edges by size of their component
##   tpr_by_size.csv  TPR of every method by size of the component of the altered edge
## Usage: Rscript analyze_ident.R
## =============================================================================
source("methods.R")
dirs <- list.dirs("results_ident", recursive = FALSE); dirs <- dirs[file.exists(file.path(dirs, "curves_raw.rds"))]
E <- 2016; CLS <- c("1", "2-3", "4-10", ">10"); cls <- function(sz) cut(sz, c(0, 1, 3, 10, Inf), labels = CLS)
rows <- list(); comp <- list(); bys <- list()
for (d in dirs) {
  r <- readRDS(file.path(d, "curves_raw.rds"))
  for (s in seq_along(r$paths)) {
    truth <- logical(E); truth[r$altered[[s]]] <- TRUE; P <- r$paths[[s]]
    det <- list()
    for (v in c(original = "BrainNetTest original", combined = "BrainNetTest combined")) {
      x <- logical(E); k <- k_from_path(P[[names(which(c(original = "BrainNetTest original", combined = "BrainNetTest combined") == v))]], 0.05)
      if (k > 0) x[P$idx[seq_len(k)]] <- TRUE; det[[v]] <- x }
    det[["FDR"]] <- p.adjust(r$pvals[, s], "BH") < 0.05
    for (t in c(0.05, 0.01, 0.001)) det[[sprintf("NBS p<%g", t)]] <- r$nbs[[sprintf("NBS p<%g", t)]][, s]
    sz <- r$comp_size[[s]]                      # in the order of r$altered[[s]]
    for (m in names(det)) { x <- det[[m]]; tp <- sum(x & truth); fp <- sum(x & !truth)
      rows[[length(rows) + 1]] <- data.frame(K = r$K, P1 = r$P1, sim = s, method = m, n_detected = tp + fp, true_pos = tp,
        false_pos = fp, tpr = tp / sum(truth), fdp = if (tp + fp) fp / (tp + fp) else 0, any = tp + fp > 0)
      hit <- x[r$altered[[s]]]
      bys[[length(bys) + 1]] <- data.frame(K = r$K, method = m, cls = cls(sz), hit = hit) }
    comp[[length(comp) + 1]] <- data.frame(K = r$K, sim = s, largest = max(sz),
      n_components = sum(1 / sz), t(sapply(CLS, function(cc) mean(cls(sz) == cc))))
  }
}
m <- do.call(rbind, rows); write.csv(m, "metrics.csv", row.names = FALSE)
se <- function(x) sd(x) / sqrt(length(x))
sm <- do.call(rbind, lapply(split(m, list(m$K, m$method), drop = TRUE), function(z) data.frame(K = z$K[1], P1 = z$P1[1], method = z$method[1],
  n_sims = nrow(z), tpr = mean(z$tpr), tpr_se = se(z$tpr), fdr = mean(z$fdp), fdr_se = se(z$fdp),
  n_any = sum(z$any), fdp_cond = if (any(z$any)) mean(z$fdp[z$any]) else NA, n_detected = mean(z$n_detected), false_pos = mean(z$false_pos))))
sm <- sm[order(sm$K, sm$method), ]; write.csv(sm, "summary.csv", row.names = FALSE)
cp <- do.call(rbind, comp); names(cp)[5:8] <- c("share_1", "share_2_3", "share_4_10", "share_gt10")
cs <- aggregate(. ~ K, cp[, setdiff(names(cp), "sim")], mean); write.csv(cs, "components.csv", row.names = FALSE)
b <- do.call(rbind, bys); tb <- aggregate(hit ~ K + method + cls, b, mean); names(tb)[4] <- "tpr"
tb$n_edges <- aggregate(hit ~ K + method + cls, b, length)$hit; write.csv(tb[order(tb$K, tb$method, tb$cls), ], "tpr_by_size.csv", row.names = FALSE)
print(sm[, c("K", "method", "tpr", "fdr", "n_any", "fdp_cond")], digits = 3, row.names = FALSE); print(cs, digits = 3)
print(reshape(tb[, c("K", "method", "cls", "tpr")], idvar = c("K", "method"), timevar = "cls", direction = "wide"), digits = 2, row.names = FALSE)
