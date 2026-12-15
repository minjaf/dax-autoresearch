import itertools
import math


def exact_contrast(a, b):
    if not isinstance(a, list) or not isinstance(b, list):
        raise TypeError("a and b must be lists")
    if not 2 <= len(a) <= 5 or not 2 <= len(b) <= 5:
        raise ValueError("each group must contain 2 to 5 observations")
    if any(not isinstance(x, (int, float)) or not math.isfinite(x) for x in a + b):
        raise ValueError("observations must be finite numbers")

    a = [float(x) for x in a]
    b = [float(x) for x in b]
    n_a, n_b = len(a), len(b)
    observed = sum(b) / n_b - sum(a) / n_a
    pooled = a + b
    extreme = 0
    total = 0

    for b_indices in itertools.combinations(range(len(pooled)), n_b):
        b_set = set(b_indices)
        perm_b = [pooled[i] for i in b_indices]
        perm_a = [pooled[i] for i in range(len(pooled)) if i not in b_set]
        perm_delta = sum(perm_b) / n_b - sum(perm_a) / n_a
        total += 1
        if abs(perm_delta) >= abs(observed) - 1e-10:
            extreme += 1

    loo_differences = []
    for i in range(n_a):
        loo_differences.append(sum(b) / n_b - (sum(a) - a[i]) / (n_a - 1))
    for i in range(n_b):
        loo_differences.append((sum(b) - b[i]) / (n_b - 1) - sum(a) / n_a)

    return observed, extreme / total, min(loo_differences), max(loo_differences)
