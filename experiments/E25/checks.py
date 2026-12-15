"""Independent worker checks with overflow safety for extreme uint64 input."""
import numpy as np


def _unique_bytes(x, name):
    a = np.asarray(x)
    if a.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional")
    if a.dtype.kind == "S":
        keys = a.tolist()
    elif a.dtype.kind == "O" and all(isinstance(v, bytes) for v in a):
        keys = a.tolist()
    else:
        raise TypeError(f"{name} must contain exact byte barcodes")
    if len(set(keys)) != len(keys):
        raise ValueError(f"duplicate barcode in {name}")
    return keys


def human_mask(hbar, hum_total, mbar, mouse_total):
    hb = _unique_bytes(hbar, "hbar")
    mb = _unique_bytes(mbar, "mbar")
    ht = np.asarray(hum_total)
    mt = np.asarray(mouse_total)
    if ht.ndim != 1 or len(ht) != len(hb) or mt.ndim != 1 or len(mt) != len(mb):
        raise ValueError("totals must be one-dimensional and match barcodes")
    for x in (ht, mt):
        if x.dtype.kind not in "iu" or np.any(x < 0):
            raise ValueError("totals must be nonnegative integers")
    lookup = {b: i for i, b in enumerate(mb)}
    missing = np.fromiter((b not in lookup for b in hb), dtype=bool, count=len(hb))
    present = ~missing
    mouse_for_human = np.zeros(len(hb), dtype=object)
    for i, b in enumerate(hb):
        if not missing[i]:
            mouse_for_human[i] = int(mt[lookup[b]])
    human_int = ht.astype(object)
    mouse_int = mouse_for_human.astype(object)
    mask = present & (human_int > 2 * mouse_int)
    return mask, missing


def mix(stage, val, n1=22, n2=24, targets=10000, seed=25):
    s = np.asarray(stage)
    v = np.asarray(val)
    if s.ndim != 1 or v.ndim != 1 or len(s) != len(v) or len(s) == 0:
        raise ValueError("stage and val must be nonempty matched 1d arrays")
    if s.dtype.kind not in "iu" or v.dtype.kind not in "iuf":
        raise ValueError("stage must be integer and val numeric")
    if not np.all(np.isfinite(v)) or np.any(v < 0) or np.any(v > 1):
        raise ValueError("val must contain finite fractions in [0, 1]")
    if any(not isinstance(n, (int, np.integer)) or n <= 0 for n in (n1, n2, targets)):
        raise ValueError("n1, n2, and targets must be positive integers")
    labels = np.unique(s)
    groups = [v[s == label] for label in labels]
    if any(len(g) == 0 for g in groups):
        raise ValueError("each stage must have observed values")
    rng = np.random.default_rng(seed)
    out = np.empty(targets, dtype=float)
    for k in range(targets):
        a = np.empty(n1)
        b = np.empty(n2)
        for sample in (a, b):
            chosen = rng.integers(len(labels), size=len(sample))
            for i, j in enumerate(chosen):
                sample[i] = groups[j][rng.integers(len(groups[j]))]
        out[k] = abs(np.median(a) - np.median(b))
    return out


if __name__ == "__main__":
    mask, missing = human_mask(
        np.array([b"a", b"b", b"c"]), np.array([9, 4, 10]),
        np.array([b"a", b"b"]), np.array([4, 2])
    )
    assert np.array_equal(mask, [True, False, False])
    assert np.array_equal(missing, [False, False, True])
    assert not human_mask([b"a"],np.array([2**64-1],dtype=np.uint64),[b"a"],np.array([2**63],dtype=np.uint64))[0][0]
    stages = np.array([1, 1, 2, 2])
    values = np.array([0.1, 0.2, 0.8, 0.9])
    x = mix(stages, values, n1=3, n2=4, targets=50, seed=7)
    assert x.shape == (50,) and np.all((x >= 0) & (x <= 1))
    assert np.array_equal(x, mix(stages, values, 3, 4, 50, 7))
