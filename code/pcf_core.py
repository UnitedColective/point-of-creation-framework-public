"""
Point of Creation Framework (PCF) - Core Implementation (Improved)

δ = ρ₁(Δ²X) + 2/3

Author: A.M. Sterling (original) + refinements
License: MIT
"""

from __future__ import annotations

import numpy as np
from scipy import stats, signal
from typing import Dict, List, Tuple, Optional, Literal


def compute_first_difference(X: np.ndarray) -> np.ndarray:
    """First difference: ΔX_t = X_{t+1} - X_t."""
    return np.diff(X, n=1)


def compute_second_difference(X: np.ndarray) -> np.ndarray:
    """Second difference: Δ²X_t = X_{t+2} - 2X_{t+1} + X_t."""
    return np.diff(X, n=2)


def lag_1_autocorrelation(
    X: np.ndarray,
    unbiased: bool = True,
) -> float:
    """
    Lag-1 autocorrelation.

    Parameters
    ----------
    X : 1-D array
    unbiased : bool
        If True (default), use the lag-denominator-adjusted estimator that divides the
        lag-1 sum by (N-1).  If False, use the classic biased estimator
        that divides by N (matches many older time-series packages).

    Returns
    -------
    float
        Sample lag-1 autocorrelation, or np.nan if undefined.
    """
    X = np.asarray(X, dtype=float)
    n = len(X)
    if n < 2:
        return np.nan

    Xc = X - np.mean(X)
    c0 = np.dot(Xc, Xc)
    if c0 == 0.0:
        return np.nan

    c1 = np.dot(Xc[:-1], Xc[1:])

    if unbiased:
        # Divide lag-1 product by (n-1), variance by n.
        # This ratio need not be unbiased or equal to Pearson correlation.
        return (c1 / (n - 1)) / (c0 / n)
    else:
        # Classic biased estimator (divide both by n)
        return c1 / c0


def compute_pcf(
    X: np.ndarray,
    ci: float = 0.95,
    n_bootstrap: int = 1000,
    block_method: Literal["stationary", "moving"] = "stationary",
    unbiased_acf: bool = True,
    min_length: int = 3,
) -> Dict:
    """
    Compute the Point of Creation Framework metric.

    δ = ρ₁(Δ²X) + 2/3

    For i.i.d. inputs with finite positive variance, the population reference is 0.
    Finite-sample expectation need not be exactly zero.

    Parameters
    ----------
    X : array-like
        Input scalar time series (length >= min_length).
    ci : float
        Confidence level for the bootstrap interval (default 0.95).
    n_bootstrap : int
        Number of bootstrap replications.
    block_method : {"stationary", "moving"}
        Block-bootstrap scheme.
    unbiased_acf : bool
        Use the lag-denominator adjustment (legacy parameter name).
    min_length : int
        Minimum allowed series length.

    Returns
    -------
    dict with keys
        delta, rho1, ci_lower, ci_upper, white_noise_floor,
        above_floor, second_differences, n_samples, n_second_diff
    """
    X = np.asarray(X, dtype=float).ravel()
    if len(X) < min_length:
        raise ValueError(f"Input series must have length >= {min_length}")

    d2 = compute_second_difference(X)
    rho1 = lag_1_autocorrelation(d2, unbiased=unbiased_acf)

    WHITE_NOISE_FLOOR = -2.0 / 3.0
    delta = rho1 - WHITE_NOISE_FLOOR   # == rho1 + 2/3

    ci_lower, ci_upper = _bootstrap_ci(
        X, ci=ci, n_bootstrap=n_bootstrap,
        block_method=block_method, unbiased_acf=unbiased_acf
    )

    return {
        "delta": float(delta),
        "rho1": float(rho1),
        "ci_lower": float(ci_lower),
        "ci_upper": float(ci_upper),
        "white_noise_floor": WHITE_NOISE_FLOOR,
        "above_floor": bool(delta > 0),
        "second_differences": d2,
        "n_samples": len(X),
        "n_second_diff": len(d2),
    }


def _bootstrap_ci(
    X: np.ndarray,
    ci: float,
    n_bootstrap: int,
    block_method: str,
    unbiased_acf: bool,
) -> Tuple[float, float]:
    """Block-bootstrap confidence interval for δ."""
    n = len(X)
    block_size = max(1, int(np.sqrt(n)))
    deltas = np.empty(n_bootstrap)

    for i in range(n_bootstrap):
        if block_method == "stationary":
            X_boot = _stationary_block_bootstrap(X, block_size)
        else:
            X_boot = _moving_block_bootstrap(X, block_size)

        d2_boot = compute_second_difference(X_boot)
        rho1_boot = lag_1_autocorrelation(d2_boot, unbiased=unbiased_acf)
        deltas[i] = rho1_boot + 2.0 / 3.0

    alpha = 1.0 - ci
    lower = np.percentile(deltas, 100 * alpha / 2)
    upper = np.percentile(deltas, 100 * (1 - alpha / 2))
    return float(lower), float(upper)


def _stationary_block_bootstrap(X: np.ndarray, block_size: int) -> np.ndarray:
    """Stationary block bootstrap (Politis & Romano)."""
    n = len(X)
    indices = []
    while len(indices) < n:
        start = np.random.randint(0, n)
        # geometric length centred on block_size
        length = np.random.geometric(1.0 / block_size)
        indices.extend(range(start, start + length))
    indices = np.asarray(indices[:n]) % n
    return X[indices]


def _moving_block_bootstrap(X: np.ndarray, block_size: int) -> np.ndarray:
    """Classic moving-block bootstrap."""
    n = len(X)
    n_blocks = int(np.ceil(n / block_size))
    starts = np.random.randint(0, n - block_size + 1, size=n_blocks)
    indices = (starts[:, None] + np.arange(block_size)).ravel()[:n]
    return X[indices]


def significance_vs_white_noise(
    pcf_result: Dict,
    n_trials: int = 10000,
    unbiased_acf: bool = True,
) -> Dict:
    """
    Monte-Carlo test of H0: series is white noise.

    Returns z-score, normal-approximation two-sided p-value, and a boolean
    significance flag. The legacy key significantly_above_floor tests either
    direction, not specifically positive deviations.
    """
    WHITE_NOISE_FLOOR = -2.0 / 3.0
    observed = pcf_result["delta"]
    n = pcf_result["n_samples"]

    wn_deltas = np.empty(n_trials)
    for i in range(n_trials):
        wn = np.random.randn(n)
        d2 = compute_second_difference(wn)
        rho1 = lag_1_autocorrelation(d2, unbiased=unbiased_acf)
        wn_deltas[i] = rho1 - WHITE_NOISE_FLOOR

    mean_wn = wn_deltas.mean()
    std_wn = wn_deltas.std(ddof=1)
    z = (observed - mean_wn) / std_wn if std_wn > 0 else 0.0
    p = 2 * (1 - stats.norm.cdf(abs(z)))

    return {
        "observed_delta": observed,
        "white_noise_mean": float(mean_wn),
        "white_noise_std": float(std_wn),
        "z_score": float(z),
        "p_value": float(p),
        "significantly_above_floor": p < 0.05,
    }


def detrend_series(X: np.ndarray, method: Literal["linear", "polynomial"] = "linear") -> np.ndarray:
    """Remove linear or quadratic trend."""
    X = np.asarray(X, dtype=float)
    if method == "linear":
        return signal.detrend(X, type="linear")
    elif method == "polynomial":
        t = np.arange(len(X))
        coeffs = np.polyfit(t, X, 2)
        return X - np.polyval(coeffs, t)
    else:
        raise ValueError("method must be 'linear' or 'polynomial'")


def windowed_pcf(
    X: np.ndarray,
    window_size: int,
    step_size: Optional[int] = None,
    **pcf_kwargs,
) -> List[Dict]:
    """Sliding-window PCF."""
    if step_size is None:
        step_size = max(1, window_size // 2)

    results = []
    for start in range(0, len(X) - window_size + 1, step_size):
        res = compute_pcf(X[start : start + window_size], **pcf_kwargs)
        res["window_start"] = start
        res["window_end"] = start + window_size
        results.append(res)
    return results


# ----------------------------------------------------------------------
# Quick self-test
# ----------------------------------------------------------------------
if __name__ == "__main__":
    np.random.seed(42)
    print("PCF Core – self test")
    print("=" * 50)

    # White noise → δ ≈ 0
    wn = np.random.randn(5000)
    r = compute_pcf(wn, n_bootstrap=200)
    print(f"White noise:  δ = {r['delta']:.4f}  "
          f"CI [{r['ci_lower']:.4f}, {r['ci_upper']:.4f}]  "
          f"(expect ≈ 0)")

    # AR(1) → δ > 0
    ar = np.zeros(5000)
    for t in range(1, len(ar)):
        ar[t] = 0.7 * ar[t - 1] + np.random.randn()
    r = compute_pcf(ar, n_bootstrap=200)
    print(f"AR(1) ρ=0.7:  δ = {r['delta']:.4f}  "
          f"CI [{r['ci_lower']:.4f}, {r['ci_upper']:.4f}]  "
          f"(expect > 0)")

    sig = significance_vs_white_noise(r, n_trials=500)
    print(f"Significance: z = {sig['z_score']:.2f}, p = {sig['p_value']:.4g}")
    print("=" * 50)
