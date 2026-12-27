"""
Improved unit tests for PCF core.
"""

import numpy as np
import pytest
from code.pcf_core import (
    compute_first_difference,
    compute_second_difference,
    lag_1_autocorrelation,
    compute_pcf,
    significance_vs_white_noise,
    detrend_series,
    windowed_pcf,
)


class TestDifferences:
    def test_first_difference_length_and_values(self):
        X = np.array([1.0, 2, 4, 7, 11])
        d1 = compute_first_difference(X)
        assert len(d1) == len(X) - 1
        np.testing.assert_allclose(d1, [1, 2, 3, 4])

    def test_second_difference_length_and_values(self):
        X = np.array([1.0, 2, 4, 7, 11])
        d2 = compute_second_difference(X)
        assert len(d2) == len(X) - 2
        np.testing.assert_allclose(d2, [1, 1, 1])


class TestAutocorrelation:
    def test_white_noise_near_zero(self):
        np.random.seed(42)
        wn = np.random.randn(20_000)
        rho = lag_1_autocorrelation(wn, unbiased=True)
        assert abs(rho) < 0.02

    def test_perfect_correlation(self):
        X = np.arange(100, dtype=float)
        rho = lag_1_autocorrelation(X, unbiased=True)
        assert rho > 0.97   # linear series; unbiased estimator slightly < 1

    def test_constant_series_returns_nan(self):
        X = np.ones(50)
        assert np.isnan(lag_1_autocorrelation(X))


class TestPCF:
    def test_white_noise_floor(self):
        np.random.seed(42)
        wn = np.random.randn(8_000)
        result = compute_pcf(wn, n_bootstrap=300)
        assert abs(result["delta"]) < 0.03
        assert result["white_noise_floor"] == pytest.approx(-2 / 3)
        assert result["above_floor"] is False or abs(result["delta"]) < 0.03

    def test_ar1_above_floor(self):
        np.random.seed(42)
        ar = np.zeros(5_000)
        for t in range(1, len(ar)):
            ar[t] = 0.75 * ar[t - 1] + np.random.randn()
        result = compute_pcf(ar, n_bootstrap=300)
        assert result["delta"] > 0.05
        assert result["above_floor"] is True
        assert result["ci_lower"] > 0  # CI should exclude zero for strong AR

    def test_output_keys(self):
        X = np.random.randn(200)
        result = compute_pcf(X, n_bootstrap=50)
        required = {
            "delta", "rho1", "ci_lower", "ci_upper",
            "white_noise_floor", "above_floor",
            "second_differences", "n_samples", "n_second_diff",
        }
        assert required.issubset(result.keys())

    def test_minimum_length(self):
        with pytest.raises(ValueError):
            compute_pcf(np.array([1.0, 2.0]))

    def test_detrend_does_not_crash(self):
        X = np.linspace(0, 10, 300) + np.random.randn(300)
        Xd = detrend_series(X, method="linear")
        r = compute_pcf(Xd, n_bootstrap=50)
        assert "delta" in r


class TestSignificance:
    def test_white_noise_not_significant(self):
        np.random.seed(0)
        wn = np.random.randn(4_000)
        result = compute_pcf(wn, n_bootstrap=100)
        sig = significance_vs_white_noise(result, n_trials=400)
        assert sig["p_value"] > 0.01 or abs(sig["z_score"]) < 2.5

    def test_ar1_significant(self):
        np.random.seed(0)
        ar = np.zeros(4_000)
        for t in range(1, len(ar)):
            ar[t] = 0.8 * ar[t - 1] + np.random.randn()
        result = compute_pcf(ar, n_bootstrap=100)
        sig = significance_vs_white_noise(result, n_trials=400)
        assert sig["z_score"] > 3
        assert sig["p_value"] < 0.01


class TestWindowed:
    def test_windowed_runs(self):
        X = np.random.randn(1_000)
        results = windowed_pcf(X, window_size=200, step_size=100, n_bootstrap=20)
        assert len(results) > 5
        assert all("window_start" in r for r in results)


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
