"""
Point of Creation Framework (PCF)

δ = ρ₁(Δ²X) + 2/3

A domain-agnostic metric for residual temporal structure that survives
second differencing. For i.i.d. inputs with finite positive variance, the population reference is δ = 0; the finite-sample estimator need not have expectation zero.
"""

from .pcf_core import (
    compute_first_difference,
    compute_second_difference,
    lag_1_autocorrelation,
    compute_pcf,
    significance_vs_white_noise,
    detrend_series,
    windowed_pcf,
)

__version__ = "2.2.0"
__author__ = "A.M. Sterling"

__all__ = [
    "compute_first_difference",
    "compute_second_difference",
    "lag_1_autocorrelation",
    "compute_pcf",
    "significance_vs_white_noise",
    "detrend_series",
    "windowed_pcf",
]
