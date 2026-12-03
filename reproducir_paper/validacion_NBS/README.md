# Independent check of the Network-Based Statistic

The historical comparison is recorded in [nbs_vs_bctpy.csv](nbs_vs_bctpy.csv). It covers four data sets at three primary thresholds. The accompanying [validation report](VALIDACION_NBS_BCT.md) describes the original experiments. The paper archive contains their results and omits their three original drivers.

The two scripts here provide a separate, runnable comparison. They use 10 nodes and 24 binary networks per group. In the first case, the edge probability within a five-node block changes from 0.25 to 0.85. In the second, every edge has probability 0.25 in both groups. The data seeds are 81 and 86. Both programs apply a two-sided pooled-variance t test at each edge (primary threshold 0.05) and measure component extent in edges.

From `reproducir_paper/validacion_NBS`, use Python 3 with bctpy 0.6.0 and the paper's R environment:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install "bctpy==0.6.0"
.venv/bin/python reference_fixture.py reference.json
Rscript --vanilla compare_fixture.R reference.json
```

For the R step using the repository's Docker image, run the following from the **repository root** after generating `reference.json`:

```sh
docker run --rm --platform linux/amd64 -v "$PWD:/paper:ro" \
  -w /paper/reproducir_paper/validacion_NBS brainnettest-paper:0.3.0 \
  Rscript --vanilla compare_fixture.R reference.json
```

The Python script runs bctpy's unmodified `nbs_bct` and records its 100 subject permutations per case (seed 3401). The R script replays those permutations using the paper's `run_nbs()`. It checks the edges within each observed component, its corrected p-value, the edges declared at 0.05 and the largest component under every permutation. Any discrepancy exits with an error.
