# Paper tables

Timing cells use the 120 archived replicate timings from the study.

## Table 1. Optimized execution time in seconds and speedup

| Nodes | n = 50 | n = 100 | n = 200 |
| --- | --- | --- | --- |
| 32 | 0.08 (287×) | 0.09 (575×) | 0.10 (1,142×\*) |
| 64 | 0.33 (752×\*) | 0.34 (1,601×\*) | 0.41 (2,739×\*) |
| 128 | 1.20 (2,920×\*) | 1.31 (5,898×\*) | 1.46 (10,674×\*) |
| 256 | 4.62 (11,997×\*) | 5.01 (23,790×\*) | 5.56 (42,377×\*) |

An asterisk marks a naive runtime estimated from a single iteration. The other speedups use an end-to-end naive run.

## Table 2. Regions with at least eight critical edges

| Largest correlations | Critical edges | Smallest correlations | Critical edges |
| --- | --- | --- | --- |
| Temporal_Mid_R | 17 | Thalamus_R | 23 |
| Temporal_Mid_L | 14 | Temporal_Pole_Mid_R | 20 |
| Rectus_R | 12 | Thalamus_L | 17 |
| Precuneus_R | 12 | Postcentral_L | 11 |
| Frontal_Med_Orb_L | 11 | Postcentral_R | 10 |
| Frontal_Med_Orb_R | 11 | Cuneus_L |  9 |
| Temporal_Inf_R | 11 | SupraMarginal_L |  8 |
| Frontal_Sup_Medial_R | 10 | Putamen_R |  8 |
| Frontal_Sup_L |  8 | Pallidum_L |  8 |
| Postcentral_R |  8 | Pallidum_R |  8 |
| Cerebelum_Crus1_R |  8 | Temporal_Pole_Mid_L |  8 |

## Table S1. BrainNetTest functions and methods

| Function | S3 class | Description |
| --- | --- | --- |
| `identify_critical_links()` | — | Iterative edge identification with prefix-sum optimization |
| `compute_test_statistic()` | — | Compute the global test statistic T for graph populations |
| `global_test()` | — | Permutation test of the null hypothesis with the combined criterion or T alone. Returns observed T, its p-value and the null distribution. |
| `compute_central_graph()` | — | Element-wise mean of adjacency matrices within a group |
| `compute_distance()` | — | Manhattan (L1) distance between a graph and a central graph |
| `compute_edge_frequencies()` | — | Edge counts and proportions across populations |
| `compute_edge_pvalues()` | — | Marginal p-values per edge (Fisher, chi-squared or proportions test) |
| `rank_edges()` | — | Order edges by ascending p-value |
| `generate_random_graph()` | — | Erdős–Rényi random graph generation |
| `generate_community_graph()` | — | Stochastic block model graph with community structure |
| `generate_category_graphs()` | — | Population of graphs with a common community structure |
| `get_critical_nodes()` | — | Extract unique nodes involved in critical edges with degree counts |
| `plot_critical_edges()` | — | Multi-panel visualization of per-population central graphs with critical edges overlaid |
| `print()` | global_test | Populations compared, observed T and permutation p-value |
| `print()` | critical_links | Compact report of populations, global test and critical set |
| `summary()` | critical_links | Adds the call, analysis settings and node-level ranking |
| `plot()` | critical_links | Method interface to plot_critical_edges() |

## Table S2. Mean optimized execution time in seconds

| Nodes | n = 50 | n = 100 | n = 200 |
| --- | --- | --- | --- |
| 32 | 0.08 | 0.09 | 0.10 |
| 64 | 0.33 | 0.34 | 0.41 |
| 128 | 1.20 | 1.31 | 1.46 |
| 256 | 4.62 | 5.01 | 5.56 |

## Table S3. Speedup relative to the naive implementation

| Nodes | n = 50 | n = 100 | n = 200 |
| --- | --- | --- | --- |
| 32 | 287× | 575× | 1,142×\* |
| 64 | 752×\* | 1,601×\* | 2,739×\* |
| 128 | 2,920×\* | 5,898×\* | 10,674×\* |
| 256 | 11,997×\* | 23,790×\* | 42,377×\* |

Asterisks have the same meaning as in Table 1.

## Table S4. Mean true-positive rate / mean false-positive rate

| Nodes | n = 50 | n = 100 | n = 200 |
| --- | --- | --- | --- |
| 32 | 0.71 / 0.004 | 0.91 / 0.002 | 0.97 / 0.000 |
| 64 | 0.73 / 0.005 | 0.91 / 0.002 | 0.98 / <0.001 |
| 128 | 0.76 / 0.008 | 0.94 / 0.003 | 0.99 / <0.001 |
| 256 | 0.77 / 0.009 | 0.94 / 0.003 | 0.99 / <0.001 |
