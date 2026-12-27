# Snapshot provenance and verification

Prepared 27 December 2026 from the original private development repository `UnitedColective/point-of-creation-framework`, source commit `1d0594f987b9049b008adf94ff3f90e9280dc9db`. The public research deposit is [Zenodo v2.2.0](https://doi.org/10.5281/zenodo.23441782). This is a selected source snapshot, not the original full repository or a new scientific version. No existing repository history or Zenodo record was altered.

## Selection

- Original MIT license, gitignore and historical test file retained byte-for-byte.
- Core Python and package init: comments/docstrings corrected; executable AST verified identical after stripping docstrings.
- Comparison example: interpretation message qualified; computational logic unchanged.
- README, citation, package metadata and requirements adapted for this snapshot; no dependency installation was tested. The metadata DOI points to the actual versioned deposit.
- New population reference note and small synthetic smoke check.
- Not included: historical manuscript (linked by DOI instead), technical-note PDF with separate rights language, EEG tables and download/analysis scripts, unfinished examples, historical Git metadata and other private development material.

## Evidence

Twelve retrieved source blobs matched their Git blob identities when recomputed. Seven synthetic checks were exercised on Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 without installing dependencies. The exact check procedure is supplied in `scripts/smoke_check.py`.

| Check | Result |
| --- | --- |
| first_difference | PASS |
| second_difference | PASS |
| constant_undefined | PASS |
| seeded_white_noise_reference | PASS |
| delta_identity | PASS |
| bootstrap_finite | PASS |
| seeded_ar1_positive | PASS |

Seeded white-noise delta: -0.0010887402058016304. Seeded AR(1) delta: 0.14955855897622128.

These are synthetic controls; they do not validate the prime-gap or biological findings, null calibration, or full test suite. The historical pytest suite was not run because pytest was not installed in the review environment. Nine older workflow runs in the development repository were reported failed; historical job logs were not retrievable. No assertion of certified release or peer review is made.

## Original Git blob identities

| Path | SHA-1 |
| --- | --- |
| README.md | `aaabdf32fe9e10c4142cda4b31465991dbc9e453` |
| LICENSE | `f83ee3fd2c2f6a6a9ac47c16d73e0f9bb7000a5f` |
| CITATION.md | `792aea1e4b3e71deab8ba48786d5afe85de265f3` |
| PAPER.md | `30d98b37dd13feffbbe9c4c550fc968cbe73b0fe` |
| code/__init__.py | `5d5e2707a6da101cf5e1335b08c0d8f833b5a15c` |
| code/pcf_core.py | `20bc98006d6872b86eaf94abcd321761fc415363` |
| pyproject.toml | `19c78766d5fd71f709658ce4362a65b41d51d8bc` |
| requirements.txt | `c35ac2b329604d3f0f647c520bc34a15c47c9ce2` |
| tests/test_pcf_core.py | `4d2f0743760de068dea0b9dde93d55fdf956efe9` |
| scripts/compare_metrics.py | `515053ccff24c867cf44cb95a1e94e9d9887e6fa` |
| .gitignore | `5089162cb3d06796bd6b7380ea33c05d44879e66` |
| docs/WHITE_NOISE_FLOOR_DERIVATION.md | `a0271eb3e69da863cbe6cb2482bb8f63cbc58f80` |
