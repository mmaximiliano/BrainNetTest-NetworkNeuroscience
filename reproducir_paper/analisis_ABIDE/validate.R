## validate.R -- bnt_strata() with unrestricted permutations reproduces
## identify_critical_links(criterion = "combined"/"original") of BrainNetTest 0.3.0
## (install it from ../paquete/BrainNetTest_0.3.0.tar.gz) on subsets of the ABIDE networks.
source("common.R"); source("bnt_strata.R")
stopifnot(packageVersion("BrainNetTest") == "0.3.0")
d <- load_abide()
set.seed(11); take <- sort(c(sample(which(d$ph$DX == 1), 40), sample(which(d$ph$DX == 2), 50)))
sub <- list(ts = d$ts[take], ph = d$ph[take, ])
for (net in c("pos", "neg")) {
  pp <- build_populations(sub, net)$populations
  ours <- bnt_strata(pp, perms = NULL, B = 500, seed = 5)
  for (cr in c("combined", "original")) {
    pk <- identify_critical_links(pp, alpha = 0.05, method = "fisher", n_permutations = 500,
                                  seed = 5, criterion = cr)
    ce <- pk$critical_edges
    e_pk <- if (is.null(ce) || !nrow(ce)) integer(0) else sort((pmax(ce$node1, ce$node2) - 1) * (pmax(ce$node1, ce$node2) - 2) / 2 + pmin(ce$node1, ce$node2))
    cat(sprintf("%s %-8s package: p = %.4f, %d edges | bnt_strata: p = %.4f, %d edges | same edges: %s\n",
                net, cr, pk$p_value, length(e_pk), ours[[cr]]$p_global, length(ours[[cr]]$critical),
                identical(as.numeric(e_pk), as.numeric(sort(ours[[cr]]$critical)))))
  }
}

## a case with a large critical set: NYU against USM (site difference)
for (net in c("pos", "neg")) {
  A <- lapply(d$ts, function(z) extreme_network(cor(z), largest = net == "pos"))
  pp <- list(NYU = A[d$ph$site == "NYU"][1:60], USM = A[d$ph$site == "USM"])
  ours <- bnt_strata(pp, perms = NULL, B = 300, seed = 9)
  for (cr in c("combined", "original")) {
    pk <- identify_critical_links(pp, alpha = 0.05, method = "fisher", n_permutations = 300,
                                  seed = 9, criterion = cr)
    ce <- pk$critical_edges
    e_pk <- sort((pmax(ce$node1, ce$node2) - 1) * (pmax(ce$node1, ce$node2) - 2) / 2 + pmin(ce$node1, ce$node2))
    cat(sprintf("site %s %-8s package: p = %.4f, %d edges | bnt_strata: p = %.4f, %d edges | same edges: %s\n",
                net, cr, pk$p_value, length(e_pk), ours[[cr]]$p_global, length(ours[[cr]]$critical),
                identical(as.numeric(e_pk), as.numeric(sort(ours[[cr]]$critical)))))
  }
}
