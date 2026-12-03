## run_abide.R <pos|neg> <B> -- main analysis of one network collection.
## BrainNetTest (combined and original criterion) and minP, Fisher + BH (q = 0.05) and
## NBS (primary thresholds p < 0.05, 0.01, 0.001; component-wise level 0.05), all
## with the same B permutations of the diagnostic labels within acquisition sites.
## Output: results/abide_<net>.rds
args <- commandArgs(TRUE); net <- args[1]; B <- as.integer(args[2])
source("common.R"); source("bnt_strata.R")
t0 <- Sys.time()
d <- load_abide()
pp <- build_populations(d, net)
perms <- perms_within(pp$site, B, seed = if (net == "pos") 2026101 else 2026102)
stopifnot(all(vapply(perms[1:50], function(idx) all(pp$site[idx] == pp$site), logical(1))))
Hf <- "results/fisher_table_374_442.rds"
H <- if (file.exists(Hf)) readRDS(Hf) else { h <- fisher_table(374, 442); saveRDS(h, Hf); h }
message(net, ": networks built, ", format(Sys.time() - t0))
bnt <- bnt_strata(pp$populations, perms = perms, H = H)
message(net, ": BrainNetTest done, ", format(Sys.time() - t0), "; combined p = ", bnt$combined$p_global,
        ", s* = ", bnt$combined$s_star, "; original p = ", bnt$original$p_global, ", s* = ", bnt$original$s_star)
pf <- fisher_pvalues(pp$populations)
bh <- which(p.adjust(pf, "BH") < 0.05)
nbs <- run_nbs(pp$populations, thr_p = c(0.05, 0.01, 0.001), B = B, perms = perms, details = TRUE)
nbs_sum <- lapply(nbs, function(x) { det <- attr(x, "details")
  keep <- which(det$comp_p < 0.05)
  list(edges = which(x), n_edges = sum(x), n_comp = length(keep), comp_size = det$comp_size[keep],
       comp_p = det$comp_p[keep]) })
message(net, ": BH ", length(bh), " edges; NBS ", paste(sapply(nbs_sum, `[[`, "n_edges"), collapse = "/"),
        " edges in ", paste(sapply(nbs_sum, `[[`, "n_comp"), collapse = "/"), " components; ", format(Sys.time() - t0))
saveRDS(list(net = net, B = B, bnt = bnt, fisher_p = pf, bh = bh, nbs = nbs_sum,
             regions = d$regions, n = lengths(pp$populations), time = format(Sys.time() - t0)),
        sprintf("results/abide_%s.rds", net))
message(net, ": done")
