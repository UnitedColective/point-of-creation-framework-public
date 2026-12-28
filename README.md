# Point of Creation Framework (PCF)

**A Unified Framework for Generative Self-Governance · v2.2.0**

A.M. Sterling · Independent researcher

[Versioned preprint](https://doi.org/10.5281/zenodo.23441782) · [All versions](https://doi.org/10.5281/zenodo.20954700) · [Repository license](LICENSE)

## Research objective

PCF examines temporal structure remaining after second differencing of a scalar sequence. It is an exploratory research framework, not an established universal law or a clinical diagnostic method.

## Definition and reference model

$$
\delta = \rho_1(\Delta^2 X) + \frac{2}{3}
$$

Here $\Delta^2 X_t = X_{t+2}-2X_{t+1}+X_t$ and $\rho_1$ is the lag-one autocorrelation of the transformed sequence.

For independent, identically distributed inputs with finite positive variance $\sigma^2$, the population variance of the second difference is $6\sigma^2$ and its lag-one covariance is $-4\sigma^2$. Therefore its population autocorrelation is $-2/3$, so the corresponding population reference value of $\delta$ is zero.

This identity is not a claim that the finite-sample estimator has exactly zero expectation. Sample centering, estimator choice, sample length and the null model matter. The implementation's `unbiased_acf` option applies a lag-denominator adjustment; its name does not establish unbiasedness of the ratio. A positive sample $\delta$ alone does not establish significance, a physical mechanism or self-governance.

## Evidence and limitations

The following values are historical results reported by the v2.2.0 manuscript, not results independently reproduced by this documentation review.

| Domain | Reported observation | Current interpretation |
| --- | --- | --- |
| Prime gaps | $\delta=+0.154$; reported interval [0.152, 0.156]; reported $N=3\times10^8$ | Reconcile exact inputs, difference order, estimator, null and frozen output before reaffirming confirmatory status. |
| Cardiac RR intervals | Healthy and CHF groups have different reported point estimates; between-group difference not significant | Directional; no diagnostic claim. |
| Neural iEEG | Superlinear hybrid-state stability scaling, three subjects | Preliminary; composite score, not direct PCF measurement. |
| Circadian expression | Reported harmonic phase alignment difference, eight time points | Exploratory; repeated probes are not independent biological replicates. Not direct PCF validation. |

See the [archived v2.2.0 paper and deposit](https://doi.org/10.5281/zenodo.23441782) for historical methods and reported results. Its stronger historical claims require the qualifications above. The original manuscript is not republished or altered here.

## Reproduction and installation

This public snapshot contains the PCF reference implementation, supporting mathematical notes and reproducibility checks. The original development history remains private. The preprint and its deposited ZIP are available through the version DOI; their byte equivalence with this source snapshot is not established. No raw third-party datasets are included.

Python 3.9+ is declared in [pyproject.toml](pyproject.toml). From a separate clean checkout, create an isolated environment and install dependencies before attempting the documented commands:

```bash
python -m venv .venv
# Activate .venv using the appropriate command for your operating system.
python -m pip install -e ".[dev]"
```

Example of the existing synthetic entry point:

```python
import numpy as np
from code.pcf_core import compute_pcf

np.random.seed(42)
X = np.random.randn(5000)
result = compute_pcf(X, ci=0.95, n_bootstrap=200)
print(result["delta"], result["ci_lower"], result["ci_upper"])
```

Historical test suite and comparative-metric entry points (not a release certification):

```bash
python -m pytest tests/ -v
python scripts/compare_metrics.py
```

Seven bounded synthetic core checks passed on Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Run `python scripts/smoke_check.py` to repeat them. The full historical pytest suite, installation, statistical calibration, and cross-platform reproduction were not certified by this check. The historical comparison script evaluates PCF, Hurst exponent and sample entropy; it was not run here.

## Repository guide

| File | Purpose |
| --- | --- |
| [Population reference derivation](docs/POPULATION_REFERENCE.md) | Mathematical baseline and scope |
| [Evidence and provenance](PROVENANCE.md) | Snapshot boundaries and checks |
| [code/pcf_core.py](code/pcf_core.py) | Reference implementation |
| [tests/test_pcf_core.py](tests/test_pcf_core.py) | Existing test suite |
| [scripts/compare_metrics.py](scripts/compare_metrics.py) | Comparative metric example |
| [pyproject.toml](pyproject.toml) | Packaging and dependencies |
| [LICENSE](LICENSE) | Repository license |

## Citation, provenance and rights

Sterling, A.M. (2026). *The Point of Creation: A Unified Framework for Generative Self-Governance* (v2.2.0). Zenodo. https://doi.org/10.5281/zenodo.23441782

The version DOI identifies the original public deposit; the packaging links in this snapshot point to that DOI. The original MIT notice is retained for the selected repository software and associated documentation. Zenodo's separately deposited materials have their own stated license (CC BY 4.0); no change to that deposit or its licensing is implied. Other development materials and datasets are excluded.

Contact: ucroutreach@proton.me

*Documentation review: 27 December 2026. Preserve the original evidence; distinguish reported results from verified reproduction.*
