import itertools
import numpy as np

def test(x):
    scores = np.asarray(x, dtype=float).mean(axis=0)
    observed = scores[4:].mean() - scores[:4].mean()
    null = np.array([
        scores[list(idx)].mean() - scores[[j for j in range(8) if j not in idx]].mean()
        for idx in itertools.combinations(range(8), 4)
    ])
    p = np.mean(np.abs(null) >= abs(observed)-1e-12)
    loo = [scores[4:].mean() - np.delete(scores[:4], i).mean() for i in range(4)]
    loo += [np.delete(scores[4:], i).mean() - scores[:4].mean() for i in range(4)]
    return float(observed), float(p), float(min(loo)), float(max(loo))

assert test(np.array([[0, 0, 0, 0, 1, 1, 1, 1]], dtype=float))[1] == 2 / 70
assert test(np.zeros((5, 8))) == (0., 1., 0., 0.)
assert test(np.array([[1.,2,3,4,5,6,7,8]])) == (4.,2/70,3.5,4.5)
