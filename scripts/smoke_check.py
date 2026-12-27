"""Deterministic synthetic checks of the v2.2.0 core, not a scientific replication."""
import importlib.util
from pathlib import Path
import json
import sys

import numpy as np
import scipy

spec = importlib.util.spec_from_file_location("pcf_core", Path(__file__).resolve().parents[1] / "code" / "pcf_core.py")
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
checks = {
    "first_difference": bool(np.array_equal(m.compute_first_difference(np.array([1., 2, 4, 7, 11])), [1, 2, 3, 4])),
    "second_difference": bool(np.array_equal(m.compute_second_difference(np.array([1., 2, 4, 7, 11])), [1, 1, 1])),
    "constant_undefined": bool(np.isnan(m.lag_1_autocorrelation(np.ones(50)))),
}
np.random.seed(42)
r = m.compute_pcf(np.random.randn(5000), n_bootstrap=200)
checks["seeded_white_noise_reference"] = bool(abs(r["delta"]) < 0.03)
checks["delta_identity"] = bool(abs(r["delta"] - (r["rho1"] + 2/3)) < 1e-14)
checks["bootstrap_finite"] = bool(np.isfinite([r["ci_lower"], r["ci_upper"]]).all() and r["ci_lower"] <= r["ci_upper"])
ar = np.zeros(5000)
np.random.seed(42)
for i in range(1, len(ar)):
    ar[i] = .75 * ar[i-1] + np.random.randn()
a = m.compute_pcf(ar, n_bootstrap=200)
checks["seeded_ar1_positive"] = bool(a["delta"] > 0.05)
print(json.dumps({"python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__, "checks": checks, "white_noise_delta": r["delta"], "ar1_delta": a["delta"]}, indent=2))
sys.exit(0 if all(checks.values()) else 1)
