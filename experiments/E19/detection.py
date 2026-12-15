"""Review-corrected worker implementation of expected UMI detection."""
import numpy as np

def rarefy(x, totals, masks, genes, k=1000):

    x = np.asarray(x)
    totals = np.asarray(totals)
    assert x.ndim == 2 and totals.shape == (x.shape[0],)
    assert len(genes) == x.shape[1] and k >= 0
    assert np.issubdtype(x.dtype, np.integer) and np.issubdtype(totals.dtype, np.integer)
    assert np.all(x >= 0) and np.all(totals >= 0) and np.all(x.sum(axis=1) <= totals)
    eligible = totals >= k
    out = []
    for population, mask in masks.items():
        mask = np.asarray(mask, dtype=bool)
        assert mask.shape == totals.shape
        cells = np.flatnonzero(mask & eligible)
        for j, gene in enumerate(genes):
            counts = x[cells, j].astype(np.int64)
            probs = np.zeros(len(cells), dtype=float)
            for i, (a, n) in enumerate(zip(counts, totals[cells])):
                if a == 0:
                    continue
                if n - a < k:
                    probs[i] = 1.0
                elif k == 0:
                    probs[i] = 0.0
                else:
                    # P(no target UMI) = C(n-a,k)/C(n,k), evaluated stably.
                    probs[i] = -np.expm1(
                        np.sum(np.log1p(-k / (float(n) - np.arange(a, dtype=float))))
                    )
            out.append({
                "population": population,
                "gene": gene,
                "n_qualifying_cells": int(len(cells)),
                "n_observed_positive_cells": int(np.count_nonzero(counts)),
                "expected_fraction_positive": float(probs.mean()) if len(cells) else float("nan"),
            })
    return out


# Toy checks: k=1 gives probability equal to the observed gene fraction per cell.
_toy = rarefy(np.array([[1], [0]]), np.array([2, 2]), {"p": np.array([1, 1])}, ["g"], k=1)
assert _toy[0]["n_qualifying_cells"] == 2
assert _toy[0]["n_observed_positive_cells"] == 1
assert np.isclose(_toy[0]["expected_fraction_positive"], 0.25)
_toy = rarefy(np.array([[2]]), np.array([2]), {"p": np.array([1])}, ["g"], k=2)
assert _toy[0]["expected_fraction_positive"] == 1.0
if __name__ == '__main__':
    from math import comb
    for n in range(1,32):
        for k in range(n+1):
            for a in range(n+1):
                p = rarefy(np.array([[a]]), np.array([n]), {'p':[1]}, ['g'], k)[0]
                assert abs(p['expected_fraction_positive'] - (1-comb(n-a,k)/comb(n,k))) < 1e-12
    print("All exact combinatorial checks passed.")

