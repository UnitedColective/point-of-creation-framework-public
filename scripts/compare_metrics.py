#!/usr/bin/env python3
"""
Comparative benchmark: δ (PCF) vs Hurst (DFA-style) vs Sample Entropy
on the same synthetic and real-like series.

Usage:
    python scripts/compare_metrics.py
"""

from __future__ import annotations

import numpy as np
from typing import Dict

# Allow running from repo root
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from code.pcf_core import compute_pcf


def hurst_dfa(X: np.ndarray, min_window: int = 10, max_window: int | None = None) -> float:
    """
    Simple DFA-style Hurst exponent estimate.
    Returns H (0.5 = white noise / Brownian, >0.5 persistent, <0.5 anti-persistent).
    """
    X = np.asarray(X, dtype=float)
    N = len(X)
    if max_window is None:
        max_window = N // 4
    # Integrate
    Y = np.cumsum(X - np.mean(X))
    windows = np.unique(np.logspace(np.log10(min_window), np.log10(max_window), 15).astype(int))
    windows = windows[windows < N // 2]
    Fs = []
    for w in windows:
        n_seg = N // w
        if n_seg < 2:
            continue
        # local linear detrend per segment
        F2 = 0.0
        for i in range(n_seg):
            seg = Y[i * w : (i + 1) * w]
            t = np.arange(w)
            coef = np.polyfit(t, seg, 1)
            trend = np.polyval(coef, t)
            F2 += np.mean((seg - trend) ** 2)
        Fs.append(np.sqrt(F2 / n_seg))
    if len(Fs) < 3:
        return np.nan
    log_w = np.log(windows[: len(Fs)])
    log_F = np.log(Fs)
    H = np.polyfit(log_w, log_F, 1)[0]
    return float(H)


def sample_entropy(X: np.ndarray, m: int = 2, r: float | None = None) -> float:
    """
    Sample Entropy (Richman & Moorman).
    Lower values → more regular / predictable.
    """
    X = np.asarray(X, dtype=float)
    N = len(X)
    if r is None:
        r = 0.2 * np.std(X)
    if N < m + 2:
        return np.nan

    def _count(template_len: int) -> int:
        count = 0
        for i in range(N - template_len):
            for j in range(i + 1, N - template_len):
                if np.max(np.abs(X[i : i + template_len] - X[j : j + template_len])) < r:
                    count += 1
        return count

    B = _count(m)
    A = _count(m + 1)
    if B == 0 or A == 0:
        return np.nan
    return float(-np.log(A / B))


def evaluate_series(name: str, X: np.ndarray) -> Dict:
    pcf = compute_pcf(X, n_bootstrap=200)
    H = hurst_dfa(X)
    # Sample entropy is O(N²); use a subsample for speed
    se = sample_entropy(X[:: max(1, len(X) // 2000)])
    return {
        "name": name,
        "delta": pcf["delta"],
        "delta_ci": (pcf["ci_lower"], pcf["ci_upper"]),
        "hurst": H,
        "sample_entropy": se,
        "n": len(X),
    }


def main():
    np.random.seed(42)
    results = []

    # 1. White noise
    wn = np.random.randn(5000)
    results.append(evaluate_series("White noise", wn))

    # 2. AR(1) persistent
    ar = np.zeros(5000)
    for t in range(1, len(ar)):
        ar[t] = 0.8 * ar[t - 1] + np.random.randn()
    results.append(evaluate_series("AR(1) ρ=0.8", ar))

    # 3. Anti-persistent (AR with negative coefficient)
    ar_neg = np.zeros(5000)
    for t in range(1, len(ar_neg)):
        ar_neg[t] = -0.6 * ar_neg[t - 1] + np.random.randn()
    results.append(evaluate_series("AR(1) ρ=-0.6", ar_neg))

    # 4. Fractional Brownian-like (simple integrated noise)
    fbm = np.cumsum(np.random.randn(5000))
    results.append(evaluate_series("Integrated noise (H≈1)", fbm))

    # 5. Strongly periodic
    t = np.arange(5000)
    periodic = np.sin(2 * np.pi * t / 50) + 0.1 * np.random.randn(5000)
    results.append(evaluate_series("Periodic + noise", periodic))

    # Print table
    print(f"{'Series':<22} {'δ':>8} {'95% CI':>18} {'Hurst':>8} {'SampEn':>8} {'N':>6}")
    print("-" * 75)
    for r in results:
        ci = f"[{r['delta_ci'][0]:.3f}, {r['delta_ci'][1]:.3f}]"
        print(f"{r['name']:<22} {r['delta']:8.4f} {ci:>18} {r['hurst']:8.3f} "
              f"{r['sample_entropy']:8.3f} {r['n']:6d}")

    print("\nInterpretation guide:")
    print("  δ > 0          → positive deviation from the population IID reference; not a significance test")
    print("  Hurst ≈ 0.5    → uncorrelated / Brownian")
    print("  Hurst > 0.5    → persistent")
    print("  SampEn low     → more regular / predictable")


if __name__ == "__main__":
    main()
