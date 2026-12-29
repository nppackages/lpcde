"""Gaussian-reference plug-in bandwidths for the two local regressions."""

from math import comb, factorial
import warnings

import numpy as np
from scipy.special import eval_hermitenorm
from scipy.stats import norm

from .lpcde_fn import _local, _powers


def _normal_dgps(t, v, mean, sd):
    z = (t - mean) / sd
    if v == 0:
        return norm.cdf(z)
    return (-1)**(v - 1) * eval_hermitenorm(v - 1, z) * norm.pdf(z) / sd**v


def _minimize(terms, a, b, r, upper, lower):
    # The squared sum of biases can have multiple minima if their signs differ.
    left, right = np.log(max(lower, 0.001)), np.log(upper)
    for _ in range(4):
        h = np.exp(np.linspace(left, right, 101))
        loss = (terms[:, 0, None] * h**a + terms[:, 1, None] * h**b)**2
        loss += terms[:, 2, None] / h**r
        i = np.argmin(loss.sum(axis=0))
        left, right = np.log(h[max(0, i - 1)]), np.log(h[min(100, i + 1)])
    return max(lower, h[i])


def _bw_rot_common(y, X, grid, x, p, q, mu, nu, kernel, regularize, integrated):
    n, d = X.shape
    sx, sy = X.std(axis=0, ddof=1), y.std(ddof=1)
    dx = (X - x) / sx
    dy = (y - y.mean()) / sy
    points = (grid - y.mean()) / sy
    if comb(d+q, q) > n or p+1 > n:
        warnings.warn("Insufficient rows for the local design. Using the full support.", stacklevel=3)
        return np.full(len(grid), max(2., np.abs(dx).max(), dy.max()-points.min(),
                                      points.max()-dy.min()) * 1.01)
    design = np.column_stack((np.ones(n), dx))
    beta = np.linalg.lstsq(design, dy, rcond=None)[0]
    sigma = np.sqrt(np.mean((dy - design @ beta)**2))
    px, py = _powers(d, q), _powers(1, p)
    # Orders of the two leading biases and of the inverse bandwidth in variance.
    a, b, r = q + 1 - nu, p + 1 - mu, d + 2*nu + max(2*mu - 1, 0)
    base = n**(-1 / (2*min(a, b) + r))
    dist = np.max(np.abs(dx), axis=1)
    xmin = np.sort(dist)[min(n, 20 + len(px)) - 1]
    floors = np.array([max(xmin, np.sort(np.abs(dy - t))[min(n, 21 + p) - 1])
                       for t in points]) * (1 + 1e-7)
    upper = max(2., dist.max(), dy.max() - points.min(), points.max() - dy.min()) * 1.01
    pilot = np.maximum(base, floors)
    lower = floors if regularize else np.zeros_like(floors)
    terms = np.full((len(grid), 3), np.nan)
    shift = -(dx @ beta[1:])
    slope = sum(np.prod((-beta[1:] / sx)**m) for m in px if sum(m) == nu)
    ordered = np.argsort(dy)
    for k, t in enumerate(points):
        if sigma <= 1e-10:
            break
        for h in (pilot[k], upper):
            xf = _local(dx / h, px, nu, sx * h, kernel)
            yf = _local(((dy - t) / h)[:, None], py, mu, [h], kernel)
            if xf is not None and yf is not None:
                break
        if xf is None or yf is None:
            continue
        wx, wy = xf[2] @ xf[1], yf[2] @ yf[1]
        bx = (wx @ shift**(q+1)) * _normal_dgps(t, mu+q+1, beta[0], sigma) / factorial(q+1)
        by = (wy @ (dy-t)**(p+1)) * slope * _normal_dgps(t, nu+p+1, beta[0], sigma) / factorial(p+1)
        if mu:
            # Integral of the squared cumulative Y weights (nested indicators).
            v = np.diff(dy[ordered]) @ np.cumsum(wy[ordered])[:-1]**2
            v *= _normal_dgps(t, 1, beta[0], sigma)
        else:
            prob = _normal_dgps(t, 0, beta[0], sigma)
            v = prob * (1 - prob)
        terms[k] = bx / h**a, by / h**b, v * (wx @ wx) * h**r
    valid = np.isfinite(terms).all(axis=1) & (terms[:, 2] > 0)
    if not valid.all():
        warnings.warn("Gaussian reference unavailable at some points. Using the pilot where needed.",
                      stacklevel=3)
    if integrated:
        common = (_minimize(terms[valid], a, b, r, upper, lower.max())
                  if valid.any() else pilot.max())
        return np.full(len(grid), common)
    return np.array([_minimize(terms[[i]], a, b, r, upper, lower[i]) if valid[i] else pilot[i]
                     for i in range(len(grid))])
