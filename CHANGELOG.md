# Changelog

Notable project changes are listed from newest to oldest.

## 2026-12-24 - Python 3.0.1

- Corrected bandwidths for the uniform and Epanechnikov kernels, integrated
  direct plug-in selection, and sampling weights in the pilot fits.
- Corrected bandwidths and standard errors with `massPoints=False`, including
  samples with tied observations. Both estimators now use all 19 default
  grid points from the 5th through the 95th percentile.
- Fixed bandwidth selection for the distribution function and higher
  derivatives. Aligned the numerical integration and optimization settings
  with R.
- Matched the reported window counts to the observations used in the fit.
  Estimates and standard errors are missing when too few distinct values
  have positive weight for the requested polynomial degree.

Thanks to Charles Coverdale (@charlescoverdale) for the examples and proposed
fixes in [issue #6](https://github.com/nppackages/lpdensity/issues/6).

## 2026-05-23 - CRAN Patch Release

- Bumped package versions for the CRAN patch release: Python `3.0.1`, R `3.0.1`, and Stata `3.0.1`.
- Relaxed only the endpoint-sensitive `nh`/`nhu` count checks in R data-driven bandwidth numerical baselines to allow one-observation variation on Apple Silicon while preserving strict comparisons for bandwidths and estimates.

## 2026-05-20 - Package Modernization

- Modernized release and repository infrastructure following the BINSREG setup, including GitHub Actions CI, Dependabot configuration, issue templates, pull request template, security policy, and Python PyPI publishing through GitHub trusted publishing.
- Renamed the active local and remote default branch from `master` to `main`, updated Stata installation URLs, and matched BINSREG GitHub repository settings for wiki, projects, issues, environments, security, and branch protection.
- Reorganized the top-level and Python READMEs, refreshed package metadata, and standardized the GPL-3 license notice.
- Updated maintainer and contributor metadata across Python, R, and Stata package files, keeping Matias D. Cattaneo as maintainer.
- Bumped package versions for the next major release: Python `3.0.0`, R `3.0`, and Stata `3.0`.
- Regenerated the Stata help PDFs for `lpdensity` and `lpbwdensity`.
- Added Python, R, and Stata numerical baseline fixtures for a deterministic local-polynomial density example.
- Added Python compatibility fixes for modern NumPy/pandas behavior in fixed-bandwidth density estimation and bandwidth-selection summaries while preserving numerical agreement with R/Stata baselines.
- Improved bandwidth-selection internals in Python, R, and Stata, including cached/reused moment calculations and a Stata ROT/IROT weight-ordering fix while preserving existing numerical baselines.
- Expanded Python, R, and Stata bandwidth-selection baselines to cover weighted DPI and ROT selectors, and reduced repeated local subsample work in Stata DPI bandwidth calculations.
- Verified package illustration and Stata help examples, updated illustration scripts to run from a clean local checkout, and refreshed R plotting code for current ggplot2 line-width conventions.
- Cleaned Python and R package trees by removing generated build artifacts, cached bytecode, obsolete Sphinx documentation output, old R manual/build artifacts, and old ad hoc comparison files while keeping source files, examples, and numerical baselines.
