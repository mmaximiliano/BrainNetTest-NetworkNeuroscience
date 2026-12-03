## =============================================================================
## common.R -- block model of Example 2 WITHOUT per-graph variation of the
## probabilities. Graphs have 64 nodes in five communities (F, C, LT, RT, O with
## 15, 10, 12, 12, 15 nodes); every edge is an independent Bernoulli variable with
## probability 0.70 within a community and 0.05 between communities, in both
## groups, except that the frontal within-community probability of the second
## group is INTRA (0.40 in the example; 0.70 = null hypothesis). Unlike the
## earlier runs (figura_bloques, figura_efectos_debiles, figura_potencia_global),
## the probabilities are the same for every graph: generate_category_graphs() is
## called with intra_prob_variation = inter_prob_variation = 0.
## =============================================================================
COMMUNITY_SIZES <- c(15, 10, 12, 12, 15)
REGIONS <- c("Frontal", "Central", "Left Temporal", "Right Temporal", "Occipital")
P_NODES <- 64; N_GROUP <- 100
regions <- rep(REGIONS, times = COMMUNITY_SIZES)
gen_blocks <- function(intra) generate_category_graphs(
  n_graphs = N_GROUP, n_nodes = P_NODES, n_communities = 5, community_sizes = COMMUNITY_SIZES,
  base_intra_prob = intra, base_inter_prob = 0.05, intra_prob_variation = 0, inter_prob_variation = 0)
make_pops <- function(INTRA) list(Control = gen_blocks(rep(0.70, 5)), Patient = gen_blocks(c(INTRA, 0.70, 0.70, 0.70, 0.70)))
