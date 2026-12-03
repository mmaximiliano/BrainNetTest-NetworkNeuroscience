"""Generate two NBS fixtures and their expected results with bctpy 0.6.0."""

import argparse
import json
from importlib.metadata import version
from pathlib import Path

import bct
import numpy as np
from scipy.stats import t


class PermutationRecorder(np.random.RandomState):
    """Record the subject orders that bctpy actually draws."""

    def __init__(self, seed):
        super().__init__(seed)
        self.orders = []

    def permutation(self, n):
        order = super().permutation(n)
        self.orders.append(order.tolist())
        return order


def fixture(case, seed):
    n_nodes, n_per_group = 10, 24
    # The R implementation indexes the upper triangle one column at a time.
    column, row = np.tril_indices(n_nodes, k=-1)
    probability = np.full((2 * n_per_group, len(row)), 0.25)
    if case == "connected":
        probability[n_per_group:, column < 5] = 0.85
    edges = (np.random.RandomState(seed).random_sample(probability.shape) < probability).astype(int)
    graphs = np.zeros((n_nodes, n_nodes, len(edges)))
    graphs[row, column, :] = graphs[column, row, :] = edges.T

    permutations = PermutationRecorder(3401)
    primary_p = 0.05
    threshold = t.isf(primary_p / 2, 2 * n_per_group - 2)
    component_p, labels, max_null = bct.nbs_bct(
        graphs[:, :, :n_per_group], graphs[:, :, n_per_group:], threshold,
        k=100, tail="both", paired=False, seed=permutations,
    )
    # Compare component membership independent of the two programs' numbering.
    membership = np.zeros(len(row), dtype=int)
    edge_p = np.ones(len(row))
    for label, p in enumerate(component_p, start=1):
        members = np.flatnonzero(labels[row, column] == label)
        membership[members] = members.min() + 1
        edge_p[members] = p
    if (case == "connected") != bool(np.any(edge_p < 0.05)):
        raise ValueError(f"Fixture does not exercise the intended {case} outcome")

    return dict(case=case, n_nodes=n_nodes, n_per_group=n_per_group, primary_p=primary_p,
                edges=edges.tolist(), subject_orders=permutations.orders,
                membership=membership.tolist(), edge_p=edge_p.tolist(),
                max_null=max_null.astype(int).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if version("bctpy") != "0.6.0":
        parser.error("Install bctpy==0.6.0 for this comparison.")
    cases = [fixture("connected", 81), fixture("null", 86)]
    args.output.write_text(json.dumps(cases), encoding="utf-8")
