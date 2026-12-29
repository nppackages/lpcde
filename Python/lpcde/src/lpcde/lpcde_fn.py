from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations_with_replacement
from math import comb, factorial
from pathlib import Path
from typing import Any
import warnings

import numpy as np
import pandas as pd
from scipy.stats import norm


ArrayLike = Any


@dataclass
class LPCDEResult:
    estimate: pd.DataFrame
    cov_mat: dict[str, np.ndarray | float]
    eff_n: np.ndarray
    opt: dict[str, Any]
    singular_flag: bool = False

    @property
    def Estimate(self) -> pd.DataFrame:
        return self.estimate

    @property
    def CovMat(self) -> dict[str, np.ndarray | float]:
        return self.cov_mat

    def coef(self, rbc: bool = False) -> pd.DataFrame:
        col = "est_RBC" if rbc else "est"
        return self.estimate[["y_grid", "bw", col]].copy()

    def vcov(self, rbc: bool = False) -> np.ndarray | float:
        key = "CovMat_RBC" if rbc else "CovMat"
        return self.cov_mat[key]

    def confint(self, level: float = 0.95, rbc: bool = True, CIuniform: bool = False,
                CIsimul: int = 2000, seed: int | None = None) -> pd.DataFrame:
        """Pointwise or simulated simultaneous intervals over estimable grid points."""
        if not 0 < level < 1:
            raise ValueError("level must be strictly between zero and one.")
        z = norm.ppf((1 + level) / 2)
        center = "est_RBC" if rbc else "est"
        se = "se_RBC" if rbc else "se"
        if CIuniform:
            if self.opt["cov_flag"] != "full":
                raise ValueError("Uniform inference requires full covariance.")
            if not isinstance(CIsimul, (int, np.integer)) or CIsimul < 1:
                raise ValueError("CIsimul must be a positive integer.")
            sd = self.estimate[se].to_numpy()
            good = np.isfinite(sd) & (sd > 0)
            if good.sum() > 1:
                cov = self.vcov(rbc)[np.ix_(good, good)]
                vals, vecs = np.linalg.eigh(cov / np.outer(sd[good], sd[good]))
                root = vecs * np.sqrt(np.maximum(vals, 0))
                sim = np.random.default_rng(seed).standard_normal((CIsimul, len(vals))) @ root.T
                z = max(z, np.quantile(np.abs(sim).max(axis=1), level))
        out = self.estimate[["y_grid", center, se]].copy()
        out["ci_l"] = out[center] - z * out[se]
        out["ci_r"] = out[center] + z * out[se]
        return out

    def summary(self) -> pd.DataFrame:
        return self.estimate.copy()

    def plot(self, rbc: bool = True, ci: bool = True, ax: Any | None = None, *,
             level: float = 0.95, CIuniform: bool = False, CIsimul: int = 2000,
             seed: int | None = None) -> Any:
        try:
            import matplotlib.pyplot as plt
        except ImportError as exc:
            raise ImportError("matplotlib is required for LPCDEResult.plot().") from exc

        if ax is None:
            _, ax = plt.subplots()
        center = "est_RBC" if rbc else "est"
        se = "se_RBC" if rbc else "se"
        x = self.estimate["y_grid"].to_numpy(dtype=float)
        y = self.estimate[center].to_numpy(dtype=float)
        order = np.argsort(x, kind="stable")
        ax.plot(x[order], y[order], label=center)
        if ci and not np.isnan(self.estimate[se].to_numpy(dtype=float)).all():
            limits = self.confint(level, rbc, CIuniform, CIsimul, seed).iloc[order]
            label = "uniform band" if CIuniform else "CI"
            ax.fill_between(x[order], limits.ci_l.to_numpy(), limits.ci_r.to_numpy(),
                            alpha=0.2, label=f"{level:.0%} {label}")
        ax.set_xlabel("y_grid")
        ax.set_ylabel("estimate")
        ax.legend()
        return ax


@dataclass
class LPBWCDEResult:
    bw: pd.DataFrame
    opt: dict[str, Any]

    @property
    def BW(self) -> pd.DataFrame:
        return self.bw

    def coef(self) -> pd.DataFrame:
        return self.bw.copy()

    def summary(self) -> pd.DataFrame:
        return self.bw.copy()


def coef(obj: LPCDEResult | LPBWCDEResult, *args: Any, **kwargs: Any) -> pd.DataFrame:
    return obj.coef(*args, **kwargs)


def vcov(obj: LPCDEResult, *args: Any, **kwargs: Any) -> np.ndarray | float:
    return obj.vcov(*args, **kwargs)


def confint(obj: LPCDEResult, *args: Any, **kwargs: Any) -> pd.DataFrame:
    return obj.confint(*args, **kwargs)


def summary(obj: LPCDEResult | LPBWCDEResult) -> pd.DataFrame:
    return obj.summary()


def plot(obj: LPCDEResult, *args: Any, **kwargs: Any) -> Any:
    return obj.plot(*args, **kwargs)


def lpcde(
    x_data: ArrayLike,
    y_data: ArrayLike,
    y_grid: ArrayLike | None = None,
    x: ArrayLike | None = None,
    bw: ArrayLike | None = None,
    p: int | None = None,
    q: int | None = None,
    p_RBC: int | None = None,
    q_RBC: int | None = None,
    mu: int | None = None,
    nu: int | None = None,
    rbc: bool = True,
    ng: int | None = None,
    cov_flag: str = "full",
    normalize: bool = False,
    nonneg: bool = False,
    grid_spacing: str = "",
    kernel_type: str = "epanechnikov",
    bw_type: str | None = None,
) -> LPCDEResult:
    """Estimate at x and the original-unit y_grid using standardized bandwidths.

    mu and nu are the outcome and total covariate derivative orders. With
    multiple covariates, each partial of order nu contributes once. The
    delete-one jackknife holds scales, bandwidths and the grid fixed.
    Density constraints apply to both orders and all deletion replicates.
    """
    x_data, y_data, x, y_grid = _sample(x_data, y_data, x, y_grid, ng, grid_spacing, bw)
    ng = len(y_grid)
    cov_flag = (cov_flag or "full").lower()
    if cov_flag not in {"full", "diag", "off"}:
        raise ValueError("Incorrect covariance estimation flag provided.")
    if not all(isinstance(v, (bool, np.bool_)) for v in (rbc, nonneg, normalize)):
        raise ValueError("rbc, nonneg and normalize must be boolean.")
    p, q, mu, nu = _orders(p, q, mu, nu, x_data.shape[1])
    if not rbc:
        p_RBC, q_RBC = p, q
    if p_RBC is None:
        p_RBC = p + 1
    if q_RBC is None:
        q_RBC = q + 1
    _check_order("p_RBC", p_RBC)
    _check_order("q_RBC", q_RBC)
    if p_RBC < p or q_RBC < q:
        raise ValueError("RBC polynomial order must be at least the estimation order.")
    if x_data.shape[1] > 1 and q_RBC > 4:
        raise ValueError("Multivariate orders above four are unsupported.")
    if (nonneg or normalize) and (mu != 1 or nu != 0):
        raise ValueError("Constraints require density estimation (mu=1, nu=0).")
    kernel_type = _check_kernel(kernel_type)

    if bw is None:
        selected_type = "imse-rot" if bw_type is None else bw_type.lower()
        bw_result = lpbwcde(
            y_data=y_data,
            x_data=x_data,
            x=x,
            y_grid=y_grid,
            p=p,
            q=q,
            mu=mu,
            nu=nu,
            kernel_type=kernel_type,
            bw_type=selected_type,
        )
        bw_vec = bw_result.bw["bw"].to_numpy(dtype=float)
        bw_type_out = selected_type
    else:
        bw_vec = _as_vector(bw)
        if bw_vec.size == 1:
            if bw_vec[0] <= 0:
                raise ValueError("Bandwidth incorrectly specified.")
            bw_vec = np.repeat(bw_vec[0], ng)
        elif bw_vec.size != ng:
            raise ValueError("Bandwidth has to be the same length as grid.")
        if not np.isfinite(bw_vec).all() or np.any(bw_vec <= 0):
            raise ValueError("Bandwidth incorrectly specified.")
        bw_type_out = "user provided"

    args = (x_data, y_data, x, y_grid, bw_vec)
    opts = (mu, nu, kernel_type, cov_flag, nonneg, normalize)
    fit = _fit(*args, p, q, *opts)
    corrected = fit if (p_RBC, q_RBC) == (p, q) else _fit(*args, p_RBC, q_RBC, *opts)
    estimate = pd.DataFrame(dict(y_grid=y_grid, bw=bw_vec, est=fit[0], est_RBC=corrected[0],
                                 se=fit[1], se_RBC=corrected[1]))
    result = LPCDEResult(
        estimate=estimate,
        cov_mat={"CovMat": fit[2], "CovMat_RBC": corrected[2]},
        eff_n=_counts(*args),
        singular_flag=fit[3] or corrected[3],
        opt={
            "p": p,
            "q": q,
            "p_RBC": p_RBC,
            "q_RBC": q_RBC,
            "mu": mu,
            "nu": nu,
            "kernel": kernel_type,
            "n": len(y_data),
            "ng": ng,
            "bw_type": bw_type_out,
            "bw": bw_vec,
            "xeval": x,
            "cov_flag": cov_flag,
            "y_data_min": float(np.min(y_data)),
            "y_data_max": float(np.max(y_data)),
            "x_data_min": float(np.min(x_data)),
            "x_data_max": float(np.max(x_data)),
            "grid_min": float(np.min(y_grid)),
            "grid_max": float(np.max(y_grid)),
        },
    )
    if np.any(result.eff_n <= 5):
        warnings.warn("Some joint windows contain five or fewer observations.", stacklevel=2)
    if result.singular_flag:
        warnings.warn("Unidentified estimates or jackknife standard errors are missing.", stacklevel=2)
    return result


def lpbwcde(
    y_data: ArrayLike,
    x_data: ArrayLike,
    x: ArrayLike | None = None,
    y_grid: ArrayLike | None = None,
    p: int | None = None,
    q: int | None = None,
    grid_spacing: str = "",
    ng: int | None = None,
    mu: int | None = None,
    nu: int | None = None,
    kernel_type: str = "epanechnikov",
    bw_type: str = "imse-rot",
    regularize: bool | None = None,
) -> LPBWCDEResult:
    """Gaussian-reference bandwidths in sample SDs and joint window counts.

    imse-rot minimizes the average approximate MSE on the grid. mse-rot
    minimizes each point separately. Regularization targets 20 plus the
    local basis size in each regression, capped at the available sample.
    """
    x_data, y_data, x, y_grid = _sample(x_data, y_data, x, y_grid, ng, grid_spacing)
    ng, n = len(y_grid), len(y_data)
    p, q, mu, nu = _orders(p, q, mu, nu, x_data.shape[1])
    bw_type = (bw_type or "imse-rot").lower()
    if bw_type not in {"mse-rot", "imse-rot"}:
        raise ValueError("Incorrect bandwidth selection method specified.")
    kernel_type = _check_kernel(kernel_type)
    if regularize is not None and not isinstance(regularize, (bool, np.bool_)):
        raise ValueError("regularize must be boolean.")
    from .lpbwcde_fn import _bw_rot_common
    bw = _bw_rot_common(y_data, x_data, y_grid, x, p, q, mu, nu, kernel_type,
                        True if regularize is None else regularize, bw_type == "imse-rot")
    nh = _counts(x_data, y_data, x, y_grid, bw)
    bw_frame = pd.DataFrame({"y_grid": y_grid, "bw": bw, "nh": nh})
    return LPBWCDEResult(
        bw=bw_frame,
        opt={
            "x": x,
            "p": p,
            "q": q,
            "mu": mu,
            "nu": nu,
            "kernel_type": kernel_type,
            "n": n,
            "ng": ng,
            "bw_type": bw_type,
            "data_min": float(np.min(y_data)),
            "data_max": float(np.max(y_data)),
            "grid_min": float(np.min(y_grid)),
            "grid_max": float(np.max(y_grid)),
        },
    )



def _orders(p, q, mu, nu, d):
    for name, value in (("p", p), ("q", q), ("mu", mu), ("nu", nu)):
        if value is not None:
            _check_order(name, value)
    if p is None:
        p = 2 if mu is None else mu + 1
    if q is None:
        q = 1 if nu is None else nu + 1
    mu = min(1, p) if mu is None else mu
    nu = 0 if nu is None else nu
    _check_order("p", p)
    _check_order("q", q)
    if mu > p or nu > q:
        raise ValueError("Derivative order cannot exceed polynomial order.")
    if d > 1 and q > 4:
        raise ValueError("Multivariate orders above four are unsupported.")
    return p, q, mu, nu


def _sample(x_data, y_data, x, y_grid, ng, grid_spacing, bw=None):
    X, y = _as_matrix(x_data), _as_vector(y_data)
    if len(y) != len(X) or not X.shape[1]:
        raise ValueError("Supply one outcome and at least one covariate per row.")
    keep = ~np.isnan(y) & ~np.isnan(X).any(axis=1)
    if not keep.all():
        warnings.warn(f"{sum(~keep)} incomplete rows omitted.", stacklevel=3)
        X, y = X[keep], y[keep]
    if len(y) < 2 or not (np.isfinite(y).all() and np.isfinite(X).all()):
        raise ValueError("At least two finite observations are required.")
    if _sd(y) <= 0 or np.any(X.std(axis=0, ddof=1) <= 0):
        raise ValueError("Each variable must have positive sample standard deviation.")
    x = np.median(X, axis=0) if x is None else _as_vector(x)
    if len(x) != X.shape[1] or not np.isfinite(x).all():
        raise ValueError("Supply one finite evaluation point per covariate.")
    if grid_spacing not in ("", "even", "quantile", "es"):
        raise ValueError("Use even or quantile grid spacing.")
    if y_grid is None:
        if ng is None:
            ng = np.size(bw) if np.size(bw) > 1 else 19
        if isinstance(ng, bool) or not isinstance(ng, (int, np.integer)) or ng < 1:
            raise ValueError("ng must be a positive integer.")
        if grid_spacing == "quantile":
            y_grid = _r_quantile(y, np.linspace(0.1, 0.9, ng))
        else:
            y_grid = np.linspace(*_r_quantile(y, [0.1, 0.9]), ng)
    grid = _as_vector(y_grid)
    if not len(grid) or not np.isfinite(grid).all():
        raise ValueError("A nonempty finite outcome grid is required.")
    return X, y, x, grid


def _powers(d, degree):
    return np.array([np.bincount(index, minlength=d) for k in range(degree + 1)
                     for index in combinations_with_replacement(range(d), k)])


def _local(z, powers, derivative, scale, kernel):
    """Map responses to local polynomial coefficients by weighted SVD."""
    inside = (np.abs(z) <= 1).all(axis=1)
    if inside.sum() < len(powers):
        return None
    z = np.where(inside[:, None], z, 0.0)
    w = inside.astype(float)
    if kernel == "triangular":
        w *= (1 - np.abs(z)).prod(axis=1)
    elif kernel == "epanechnikov":
        w *= (1 - z**2).prod(axis=1)
    design = np.ones((len(z), len(powers)))
    for j in range(z.shape[1]):
        design *= z[:, j, None] ** powers[:, j]
    root = np.sqrt(w)
    u, s, vt = np.linalg.svd(root[:, None] * design, full_matrices=False)
    if s[-1] <= np.finfo(float).eps * max(design.shape) * s[0]:
        return None
    linear = (vt.T / s) @ u.T * root
    e = np.zeros(len(powers))
    for i in np.flatnonzero(powers.sum(axis=1) == derivative):
        e[i] = np.prod([factorial(int(k)) / v**int(k) for k, v in zip(powers[i], scale)])
    return design, linear, e


def _trapezoids(grid):
    idx = np.argsort(grid)
    widths = np.diff(grid[idx])
    if not len(widths) or np.any(widths <= 0):
        raise ValueError("Normalization requires at least two distinct, nonrepeated grid points.")
    weights = np.empty(len(grid))
    weights[idx] = (np.r_[0, widths] + np.r_[widths, 0]) / 2
    return weights


def _fit(X, y, x, grid, bw, p, q, mu, nu, kernel, cov_flag, nonneg, normalize):
    n, ng = len(y), len(grid)
    sx, sy = X.std(axis=0, ddof=1), _sd(y)
    order = np.argsort(y, kind="stable")
    dx, y = (X[order] - x) / sx, y[order]
    first = np.searchsorted(y, y)
    last = np.searchsorted(y, y, side="right") - 1
    if comb(X.shape[1] + q, q) > n or p + 1 > n:
        missing = np.full(ng, np.nan)
        cov = np.nan if cov_flag == "off" else np.full((ng, ng), np.nan)
        return missing, missing, cov, True
    px, py = _powers(X.shape[1], q), _powers(1, p)
    inference = cov_flag != "off"
    values = np.full((1 + n * inference, ng), np.nan)
    for k, (point, h) in enumerate(zip(grid, bw)):
        xfit = _local(dx / h, px, nu, sx * h, kernel)
        yfit = _local(((y - point) / sy / h)[:, None], py, mu, [sy * h], kernel)
        if xfit is None or yfit is None:
            continue
        B, Lx, ex = xfit
        A, Ly, ey = yfit
        # First-stage coefficients for every threshold, including all ties.
        P = Lx.T.cumsum(axis=0)[last]
        D = Ly @ P
        values[0, k] = ey @ D @ ex
        if not inference:
            continue
        rx = 1 - (B * Lx.T).sum(axis=1)
        ry = 1 - (A * Ly.T).sum(axis=1)
        # A leverage near one can indicate either rank loss or cancellation.
        # Refit those deletions explicitly before declaring the SE unavailable.
        unstable = (rx < 1e-6) | (ry < 1e-6)
        rx[unstable] = ry[unstable] = 1
        # Deleting row i changes both local regressions. The reverse sum
        # accounts for every threshold >= y_i. No n by n indicator matrix.
        lx, ly = (ex @ Lx) / rx, (ey @ Ly) / ry
        tail = Ly.T[::-1].cumsum(axis=0)[::-1][first]
        delta = B @ D.T - tail
        cross = (A * delta).sum(axis=1) - (B * P).sum(axis=1) + 1
        values[1:, k] = (values[0, k] + lx * (delta @ ey)
                         + ly * ((A @ D - P) @ ex + lx * cross))
        for i in np.flatnonzero(unstable):
            keep = np.arange(n) != i
            xf = _local(dx[keep] / h, px, nu, sx * h, kernel)
            yf = _local(((y[keep] - point) / sy / h)[:, None], py, mu, [sy * h], kernel)
            if xf is None or yf is None:
                values[i+1, k] = np.nan
                break
            ends = last[keep] - (last[keep] >= i)
            values[i+1, k] = (ey @ yf[1]) @ np.cumsum(ex @ xf[1])[ends]
    if nonneg:
        np.maximum(values, 0, out=values)
    if normalize:
        mass = values @ _trapezoids(grid)
        bad = ~np.isfinite(mass) | (mass <= 0)
        if bad.any():
            warnings.warn("Nonpositive or unavailable density mass. Affected normalized fits are missing.",
                          stacklevel=3)
            mass[bad] = np.nan
        values /= mass[:, None]
        if bad[0]:
            values[:] = np.nan
    se = np.full(ng, np.nan)
    cov = np.nan
    if inference:
        centered = values[1:] - values[1:].mean(axis=0)
        factor = (n - 1) / n
        if cov_flag == "diag":
            cov = np.full((ng, ng), np.nan)
            np.fill_diagonal(cov, factor * (centered**2).sum(axis=0))
        else:
            cov = factor * (centered.T @ centered)
        se = np.sqrt(cov.diagonal())
    return values[0], se, cov, not np.isfinite(values).all()


def _counts(X, y, x, grid, bw):
    dx = np.max(np.abs((X - x) / X.std(axis=0, ddof=1)), axis=1)
    sy = _sd(y)
    return np.array([np.sum((dx <= h) & (np.abs(y - g) / sy <= h))
                     for g, h in zip(grid, bw)])


def _r_quantile(x: np.ndarray, probs: ArrayLike) -> np.ndarray:
    return np.quantile(np.asarray(x, dtype=float), probs, method="linear")


def _as_vector(x: ArrayLike) -> np.ndarray:
    arr = np.asarray(x, dtype=float)
    if arr.ndim > 2 or (arr.ndim == 2 and 1 not in arr.shape):
        raise ValueError("Expected a vector.")
    return arr.reshape(-1)


def _as_matrix(x: ArrayLike) -> np.ndarray:
    arr = np.asarray(x, dtype=float)
    if arr.ndim == 0:
        arr = arr.reshape(1, 1)
    elif arr.ndim == 1:
        arr = arr.reshape(-1, 1)
    elif arr.ndim > 2:
        raise ValueError("Expected a vector or matrix.")
    return arr


def _sd(x: np.ndarray) -> float:
    return float(np.std(np.asarray(x, dtype=float), ddof=1))


def _check_order(name: str, value: int) -> None:
    if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < 0 or value > 20:
        raise ValueError(f"Polynomial or derivative order {name} incorrectly specified.")


def _check_kernel(kernel_type: str) -> str:
    kernel_type = (kernel_type or "epanechnikov").lower()
    if kernel_type not in {"triangular", "uniform", "epanechnikov"}:
        raise ValueError("Kernel function incorrectly specified.")
    return kernel_type


def load_r_fixture_rows(path: str | Path) -> pd.DataFrame:
    out = pd.read_csv(path)
    out["value"] = pd.to_numeric(out["value"], errors="coerce")
    return out
