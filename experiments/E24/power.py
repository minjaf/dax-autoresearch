import math

def power(n, prior_events, prior_total):
    """Probability of at least one marker in n reads under the Jeffreys beta-binomial posterior."""
    for name, value in (("n", n), ("prior_events", prior_events), ("prior_total", prior_total)):
        if isinstance(value, bool) or not isinstance(value, int):
            raise TypeError(f"{name} must be an integer")
    if n < 0:
        raise ValueError("n must be nonnegative")
    if prior_events < 0 or prior_total < 0 or prior_events > prior_total:
        raise ValueError("prior counts must satisfy 0 <= prior_events <= prior_total")

    alpha = prior_events + 0.5
    beta = prior_total - prior_events + 0.5
    log_no_marker = (
        math.lgamma(beta + n)
        - math.lgamma(beta)
        + math.lgamma(alpha + beta)
        - math.lgamma(alpha + beta + n)
    )
    return -math.expm1(log_no_marker)
