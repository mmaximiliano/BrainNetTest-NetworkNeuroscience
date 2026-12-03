## =============================================================================
## make_combined_test.R -- Supporting Information Figure S2 (combined test) for
## version 6. Panels a-c and e and the distance example of panel d are those of
## ../nbs_compare/results_comb (unchanged); the block-model bars of panel d
## (intra-frontal probability 0.40 and 0.55) are replaced by the runs without
## per-graph variation, ../figura_bloques_v6/results_ident/blocks_{0.40,0.55}
## (same rows: original and combined criterion, alpha = 0.05, and Fisher + BH, q = 0.05).
## Output: results_comb_v6/ (CSV files and summary.csv), combined_test.pdf/.png
## =============================================================================
source("../figura_distancia_anat/methods.R")
OUT <- "results_comb_v6"; dir.create(OUT, showWarnings = FALSE)
for (f in list.files("../nbs_compare/results_comb", "^(single|isolated|null|ex2)_.*\\.csv$", full.names = TRUE)) file.copy(f, OUT, overwrite = TRUE)
for (e in c(0.40, 0.55)) {
  d <- sprintf("../figura_bloques_v6/results_ident/blocks_%.2f", e)
  r <- readRDS(file.path(d, "curves_raw.rds")); truth <- readRDS(file.path(d, "meta.rds"))$truth
  rows <- list()
  for (s in seq_along(r$paths)) { P <- r$paths[[s]]
    add <- function(m, gp, det) { tp <- sum(det & truth); fp <- sum(det & !truth)
      rows[[length(rows) + 1]] <<- data.frame(mode = "ex1", nodes = 64, param = e, sim = s, method = m, global_p = gp,
        true_pos = tp, false_pos = fp, tpr = tp / sum(truth), any_detected = as.integer(tp + fp > 0)) }
    for (v in c(BNT = "original", Comb = "combined")) { det <- logical(length(truth)); k <- k_from_path(P[[v]], 0.05)
      if (k > 0) det[P$idx[seq_len(k)]] <- TRUE; add(names(which(c(BNT = "original", Comb = "combined") == v)), P[[v]][1], det) }
    add("FDR", NA, p.adjust(r$pvals[, s], "BH") < 0.05) }
  write.csv(do.call(rbind, rows), file.path(OUT, sprintf("ex1_%.2f.csv", e)), row.names = FALSE)
}
Sys.setenv(RES_DIR = OUT, FIG_NAME = "combined_test")
source("combined_figure.R")      # same script as ../nbs_compare used to draw Figure S2
s <- read.csv(file.path(OUT, "summary.csv")); print(s[s$mode == "ex1", c("param", "Method", "tpr", "fdp")], digits = 3, row.names = FALSE)
