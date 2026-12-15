import numpy as np
from scipy.optimize import minimize


def mixture(R, y):
    """Fit nonnegative source proportions summing to one; return a length-k array."""
    R = np.asarray(R, dtype=float)
    y = np.asarray(y, dtype=float)

    if R.ndim != 2:
        raise ValueError("R must be a 2D reference matrix")
    if y.ndim != 1:
        raise ValueError("y must be a 1D observed vector")
    n, k = R.shape
    if n == 0 or k == 0 or y.shape != (n,):
        raise ValueError("R and y must have compatible, nonempty shapes")
    if not np.all(np.isfinite(R)) or not np.all(np.isfinite(y)):
        raise ValueError("R and y must contain only finite values")

    # Scale each marker using reference data only. The floor protects zero
    # or near-zero marker maxima from division by zero or excessive scaling.
    floor = np.finfo(float).eps
    scale = np.maximum(np.max(np.abs(R), axis=1), floor)
    A = R / scale[:, None]
    b = y / scale

    def objective(p):
        residual = A @ p - b
        return 0.5 * np.dot(residual, residual)

    def gradient(p):
        return A.T @ (A @ p - b)

    result = minimize(
        objective,
        np.full(k, 1.0 / k),
        jac=gradient,
        method="SLSQP",
        bounds=[(0.0, 1.0)] * k,
        constraints={
            "type": "eq",
            "fun": lambda p: np.sum(p) - 1.0,
            "jac": lambda p: np.ones(k),
        },
        options={"ftol": 1e-12, "maxiter": 2000},
    )
    if not result.success or not np.all(np.isfinite(result.x)):
        raise RuntimeError(f"Constrained least-squares fit failed: {result.message}")

    proportions = np.clip(result.x, 0.0, 1.0)
    total = proportions.sum()
    if not np.isfinite(total) or total <= 0.0:
        raise RuntimeError("Constrained least-squares fit returned invalid proportions")
    proportions /= total
    if not np.all(proportions >= 0.0) or not np.isclose(
        proportions.sum(), 1.0, rtol=0.0, atol=1e-12
    ):
        raise RuntimeError("Constrained least-squares fit returned invalid proportions")
    return proportions


if __name__ == "__main__":
    # Three pure-source cases and one mixed-source case.
    R = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.2, 0.3, 0.5],
        ]
    )

    for source in range(3):
        y = R[:, source]
        fitted = mixture(R, y)
        expected = np.eye(3)[source]
        assert np.allclose(fitted, expected, atol=1e-7)

    expected_mix = np.array([0.2, 0.3, 0.5])
    y_mix = R @ expected_mix
    fitted_mix = mixture(R, y_mix)
    assert np.allclose(fitted_mix, expected_mix, atol=1e-7)
