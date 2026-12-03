## =============================================================================
## common.R -- ABIDE I application (NETN version 10)
## Data: folder datos_ABIDE (one RDS of AAL116 time series and one phenotype CSV
## per site; CPAC, band-pass filtered, no global signal regression; mean FD <= 0.2).
## 816 participants (374 ASD, 442 controls) from the 20 sites of ABIDE I.
## Networks: for each participant, the 10% largest ("pos") or the 10% smallest
## ("neg") of the 6,670 Pearson correlations between the 116 AAL regions.
## BrainNetTest (combined and original criterion), minP, Fisher + BH and NBS, with
## the diagnostic labels permuted WITHIN acquisition sites.
## =============================================================================
DATA_DIR <- Sys.getenv("ABIDE_DIR", "../datos_ABIDE")   # folder with the series and phenotype files of each site
DENSITY  <- 0.10
source("methods.R")      # stack_edges, fisher_table, run_nbs, ... (simulation code)

load_abide <- function(dir = DATA_DIR) {
  sites <- sub("^series_temporales_dani_(.*)_AAL116\\.rds$", "\\1",
               list.files(dir, "^series_temporales_dani_.*\\.rds$"))
  ts <- list(); ph <- list()
  for (s in sites) {
    x <- readRDS(file.path(dir, sprintf("series_temporales_dani_%s_AAL116.rds", s)))
    p <- read.csv(file.path(dir, sprintf("fenotipo_dani_%s_AAL116.csv", s)), stringsAsFactors = FALSE)
    id <- as.integer(sub(".*_", "", names(x))); m <- match(id, p$SUB_ID); stopifnot(!anyNA(m))
    ts <- c(ts, x)
    ph[[s]] <- data.frame(SUB_ID = id, site = s, DX = p$DX_GROUP[m], age = p$AGE_AT_SCAN[m],
                          sex = p$SEX[m], fd = p$func_mean_fd[m], n_tp = sapply(x, nrow))
  }
  ph <- do.call(rbind, ph); rownames(ph) <- NULL
  stopifnot(nrow(ph) == 816, sum(ph$DX == 1) == 374, sum(ph$DX == 2) == 442, max(ph$fd) <= 0.2)
  list(ts = ts, ph = ph, regions = colnames(ts[[1]]))
}

## binary adjacency matrix of the `DENSITY` largest (or smallest) correlations
extreme_network <- function(R, largest) {
  ut <- which(upper.tri(R)); r <- R[ut]
  k <- round(DENSITY * length(r))
  sel <- ut[order(r, decreasing = largest)[seq_len(k)]]
  A <- matrix(0L, nrow(R), ncol(R)); A[sel] <- 1L; A + t(A)
}

## the networks of every participant (in the order of d$ph)
make_networks <- function(d, net = c("pos", "neg")) {
  net <- match.arg(net)
  lapply(d$ts, function(z) extreme_network(cor(z), largest = net == "pos"))
}
## populations (label 1 = ASD first, label 2 = controls second) and the site of each
## graph in that order
pops_from <- function(A, labels, site) {
  o <- c(which(labels == 1), which(labels == 2))
  list(populations = list(ASD = A[labels == 1], TD = A[labels == 2]), site = site[o], order = o)
}
build_populations <- function(d, net = c("pos", "neg"), labels = d$ph$DX)
  pops_from(make_networks(d, net), labels, d$ph$site)

## labels permuted within sites (negative control)
labels_within <- function(labels, site) {
  for (g in split(seq_along(site), site)) labels[g] <- labels[g][sample.int(length(g))]
  labels
}

## B permutations of the graphs that keep every graph within its site:
## idx[[b]][i] is the graph whose label graph i receives (as in run_nbs(perms =))
perms_within <- function(site, B, seed) {
  set.seed(seed); n <- length(site); groups <- split(seq_len(n), site)
  lapply(seq_len(B), function(b) { idx <- seq_len(n)
    for (g in groups) idx[g] <- g[sample.int(length(g))]; idx })
}
