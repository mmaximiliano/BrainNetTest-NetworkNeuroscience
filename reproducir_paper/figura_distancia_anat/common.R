## =============================================================================
## common.R -- distance-dependent model in the ANATOMICAL frame.
## The coordinate file of the original example (maxi_128_3D_electrodos.csv) has x
## towards the nose and y towards the LEFT ear, whereas the region rule assumes
## y towards the nose; the regions of the earlier analyses were therefore rotated
## by 90 degrees ("Frontal" was the left side). Here the coordinates are rotated
## to x = right ear, y = nose, z = vertex (data/electrodes_128.csv), which leaves
## all distances unchanged and makes the regions anatomical. The 64- and 32-
## electrode montages are the BioSemi 64 and 32 caps, each position assigned to
## the nearest unused electrode of the 128-electrode cap (MNE standard montages).
## =============================================================================
load_montage <- function(n_elec) {
  e <- read.csv(sprintf("data/electrodes_%d.csv", n_elec))
  coords <- as.matrix(e[, c("x", "y", "z")]); D <- as.matrix(dist(coords))
  region <- character(nrow(coords))
  for (i in seq_len(nrow(coords))) { x <- coords[i, 1]; y <- coords[i, 2]; z <- coords[i, 3]
    region[i] <- if (y > 0.3) "Frontal" else if (y < -0.5) "Occipital" else if (z > 0.7) "Central"
      else if (x < -0.5 && abs(y) < 0.5) "Left Temporal" else if (x > 0.5 && abs(y) < 0.5) "Right Temporal"
      else if (y > 0) "Frontal" else if (abs(x) > abs(y)) (if (x < 0) "Left Temporal" else "Right Temporal") else "Occipital" }
  list(electrodes = e, coords = coords, D = D, regions = region, frontal_idx = which(region == "Frontal"))
}
## one population of graphs: edge probability exp(-1.5 d), and exp(-lambda_f d)
## for every edge with at least one frontal electrode
make_pops <- function(M, lambda_f, n_group = 100) {
  graph <- function(lf) { n <- nrow(M$D); P <- exp(-1.5 * M$D)
    for (i in M$frontal_idx) { P[i, ] <- exp(-lf * M$D[i, ]); P[, i] <- P[i, ] }
    diag(P) <- 0; adj <- matrix(0L, n, n); ut <- which(upper.tri(adj), arr.ind = TRUE)
    adj[ut] <- rbinom(nrow(ut), 1, P[ut]); adj + t(adj) }
  list(Control = lapply(seq_len(n_group), function(i) graph(1.5)),
       Patient = lapply(seq_len(n_group), function(i) graph(lambda_f)))
}
