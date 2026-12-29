# Local Polynomial Conditional Density Methods

The `lpcde` package implements bandwidth selection, point estimation, and inference procedures for local polynomial conditional distribution and density methods.

- `lpcde`: local polynomial conditional CDF, PDF, and derivative estimation with pointwise and uniform inference.
- `lpbwcde`: rule-of-thumb bandwidth selection for local polynomial conditional density estimation.

## Numerical changes in 1.1.0

**Recheck saved bandwidths.** A bandwidth of 1 now means one sample standard deviation in Y and one in each covariate. This applies to selected and supplied bandwidths. Grids, estimates and derivatives use original units. With multiple covariates, a positive `nu` sums the partials of that total order once each.

Both regressions include ties. The first estimates a conditional CDF at every observed outcome. The second uses all observations in the outcome window. Joint window counts include endpoints. Sparse windows trigger a warning and estimable fits are retained.

The Gaussian rule of thumb fits a linear conditional mean and constant residual variance. Pilot local polynomial weights approximate both leading bias terms and the variance. The default `imse-rot` minimizes approximate MSE averaged over grid points. Use `mse-rot` for pointwise bandwidths.

The delete-one jackknife keeps sample scales, evaluation points and bandwidths fixed. Both polynomial orders and every refit honor density constraints. `nonneg` clips at zero before optional trapezoidal normalization over the specified grid. The grid must have distinct points, and the integral must be positive. Near the zero constraint, ordinary Gaussian intervals can be unreliable.

Unidentified estimates and standard errors are missing. Uniform bands require full covariance and use the estimable grid. Set a seed for reproducible simulated critical values.

## R Implementation

To install/update in R type:
```
install.packages('lpcde')
```

- Help: [R Manual](https://cran.r-project.org/web/packages/lpcde/lpcde.pdf), [CRAN repository](https://CRAN.R-project.org/package=lpcde).

- Replication: [R illustration](replication/lpcde_illustration.R), [Python illustration](replication/lpcde_illustration.py), [Stata illustration](replication/lpcde_illustration.do), [software article replication](replication/lpcde_replication.R), [comparison illustration](replication/lpcde_comparison.R).

## Python Implementation

To install/update locally from this repository:
```
pip install lpcde
```

- Help: [Python README](Python/lpcde/README.md), [illustration script](replication/lpcde_illustration.py).

- Development usage:
```
from lpcde import lpcde, lpbwcde
```

The Python implementation mirrors the R `lpcde` and `lpbwcde` numerical paths and includes cross-language regression tests against R-generated fixtures.

## Stata Implementation

To install/update in Stata type:
```
net install lpcde, from(https://raw.githubusercontent.com/nppackages/lpcde/main/stata) replace
```

- Commands: `lpcde` for estimation and inference, `lpbwcde` for bandwidth selection.

- Help: [lpcde](stata/lpcde.pdf), [lpbwcde](stata/lpbwcde.pdf).

- Replication: [do-file](replication/lpcde_illustration.do).

The Stata implementation is standalone Stata/Mata code, with numerical smoke tests intended to keep it aligned with the R and Python baselines.


## References

### Software and Implementation

- Cattaneo, Chandak, Jansson and Ma (2025): [lpcde: Estimation and Inference for Local Polynomial Conditional Density Estimators](https://mdcattaneo.github.io/papers/Cattaneo-Chandak-Jansson-Ma_2025_JOSS.pdf).<br>
_Journal of Open Source Software_ 10(107): 7241.<br>
[Companion arXiv version](https://mdcattaneo.github.io/papers/Cattaneo-Chandak-Jansson-Ma_2025_JOSS--arXiv.pdf)


### Technical and Methodological

- Cattaneo, Chandak, Jansson and Ma (2024): [Boundary Adaptive Local Polynomial Conditional Density Estimators](https://nppackages.github.io/references/Cattaneo-Chandak-Jansson-Ma_2024_Bernoulli.pdf).<br>
Bernoulli 30(4): 3193-3223.<br>
[Supplemental appendix](https://nppackages.github.io/references/Cattaneo-Chandak-Jansson-Ma_2024_Bernoulli--Supplemental.pdf).


## Funding

This work was supported in part by the National Science Foundation through grants [SES-1947805](https://www.nsf.gov/awardsearch/show-award/?AWD_ID=1947805), SES-1947662, [DMS-2210561](https://www.nsf.gov/awardsearch/show-award/?AWD_ID=2210561), and [SES-2241575](https://www.nsf.gov/awardsearch/show-award/?AWD_ID=2241575), and by the National Institutes of Health through grant R01 GM072611-16.


<br><br>
