# LPCDE

The `lpcde` Python package implements local polynomial conditional distribution and density estimation with bandwidth selection.

- `lpcde`: local polynomial conditional CDF, PDF, and derivative estimation with pointwise and uniform inference quantities.
- `lpbwcde`: rule-of-thumb bandwidth selection for local polynomial conditional density estimation.

Website: [https://nppackages.github.io/lpcde/](https://nppackages.github.io/lpcde/).

Source code: [https://github.com/nppackages/lpcde](https://github.com/nppackages/lpcde).

## Authors

Matias D. Cattaneo (<matias.d.cattaneo@gmail.com>)

Rajita Chandak (<rajita.chandak@gmail.com>)

Michael Jansson (<michael.jansson.berkeley@gmail.com>)

Xinwei Ma (<xinweima.pku@gmail.com>)

## Installation

To install locally from the repository:
```
pip install -e Python/lpcde
```

## Usage

```
import numpy as np
from lpcde import confint, lpbwcde, lpcde, plot, summary, vcov

x_data = np.random.normal(size=500)
y_data = np.random.normal(loc=x_data, scale=1)
y_grid = np.linspace(-1, 1, 5)

fit = lpcde(x_data=x_data, y_data=y_data, y_grid=y_grid, x=0, bw=0.5)
bw = lpbwcde(y_data=y_data, x_data=x_data, x=0, y_grid=y_grid)
summary(fit)
confint(fit)
confint(fit, CIuniform=True, CIsimul=5000, seed=42)
```

Replication examples are available in `replication/lpcde_illustration.py` and `replication/lpcde_replication.py`.

## Numerical changes in 1.1.0

**Recheck saved bandwidths.** A bandwidth of 1 now means one sample standard deviation in Y and one in each covariate. This applies to selected and supplied bandwidths. Grids, estimates and derivatives use original units. With multiple covariates, a positive `nu` sums the partials of that total order once each.

Both regressions include ties. The first estimates a conditional CDF at every observed outcome. The second uses all observations in the outcome window. Joint window counts include endpoints. Sparse windows trigger a warning and estimable fits are retained.

The Gaussian rule of thumb fits a linear conditional mean and constant residual variance. Pilot local polynomial weights approximate both leading bias terms and the variance. The default `imse-rot` minimizes approximate MSE averaged over grid points. Use `mse-rot` for pointwise bandwidths.

The delete-one jackknife keeps sample scales, evaluation points and bandwidths fixed. Both polynomial orders and every refit honor density constraints. `nonneg` clips at zero before optional trapezoidal normalization over the specified grid. The grid must have distinct points, and the integral must be positive. Near the zero constraint, ordinary Gaussian intervals can be unreliable.

Unidentified estimates and standard errors are missing. Uniform bands require full covariance and use the estimable grid. Set a seed for reproducible simulated critical values.

## Dependencies

- numpy
- pandas
- scipy
- matplotlib

## References

### Software and Implementation

- Cattaneo, Chandak, Jansson and Ma (2025): [lpcde: Estimation and Inference for Local Polynomial Conditional Density Estimators](https://mdcattaneo.github.io/papers/Cattaneo-Chandak-Jansson-Ma_2025_JOSS.pdf).<br>
_Journal of Open Source Software_ 10(107): 7241.

### Technical and Methodological

- Cattaneo, Chandak, Jansson and Ma (2024): [Boundary Adaptive Local Polynomial Conditional Density Estimators](https://nppackages.github.io/references/Cattaneo-Chandak-Jansson-Ma_2024_Bernoulli.pdf).<br>
Bernoulli 30(4): 3193-3223.
