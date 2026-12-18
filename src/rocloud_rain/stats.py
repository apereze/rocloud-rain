"""Trends and multiple testing for the trend maps (Fig. 7)."""

from __future__ import annotations

import numpy as np


def bootstrap_trend(
    years: np.ndarray, values: np.ndarray, n_boot: int, rng: np.random.Generator
) -> tuple[float, float, float, float]:
    """OLS trend and its bootstrap significance.

    The (year, value) pairs are resampled with replacement, as the draft did;
    resamples with a single year have no slope and are dropped.
    Returns (slope, p, ci_low, ci_high): slope is the OLS slope of the data,
    p the two-sided bootstrap p-value 2 min(P*(b <= 0), P*(b >= 0)) (with the
    +1 correction of Davison and Hinkley), so p < alpha exactly when 0 lies
    outside the percentile interval of level 1 - alpha; ci is the 95 % interval.
    """
    x = np.asarray(years, float)
    y = np.asarray(values, float)
    n = x.size
    if n < 3 or np.all(x == x[0]):
        return np.nan, np.nan, np.nan, np.nan
    slope = np.polyfit(x, y, 1)[0]
    idx = rng.integers(0, n, size=(n_boot, n))
    xb, yb = x[idx], y[idx]
    xa = xb - xb.mean(axis=1, keepdims=True)
    sxx = (xa**2).sum(axis=1)
    ok = sxx > 0
    b = (xa * (yb - yb.mean(axis=1, keepdims=True))).sum(axis=1)[ok] / sxx[ok]
    k = b.size
    p = 2 * min((np.sum(b <= 0) + 1) / (k + 1), (np.sum(b >= 0) + 1) / (k + 1))
    lo, hi = np.percentile(b, [2.5, 97.5])
    return float(slope), float(min(p, 1.0)), float(lo), float(hi)


def fdr_bh(p: np.ndarray, alpha: float) -> tuple[np.ndarray, float]:
    """Benjamini-Hochberg false discovery rate (Wilks 2016, BAMS 97, 2263).

    p: p-values of the local tests (NaN = no test). A test is significant when
    its p-value is <= p_fdr = max{p_(i) : p_(i) <= (i / N) alpha}, N being the
    number of tests. Returns (significant, p_fdr); p_fdr is 0 when none passes.
    """
    p = np.asarray(p, float)
    valid = np.isfinite(p)
    ps = np.sort(p[valid])
    n = ps.size
    if n == 0:
        return np.zeros(p.shape, bool), 0.0
    below = ps <= alpha * np.arange(1, n + 1) / n
    p_fdr = float(ps[below].max()) if below.any() else 0.0
    sig = np.zeros(p.shape, bool)
    sig[valid] = p[valid] <= p_fdr if p_fdr > 0 else False
    return sig, p_fdr


def storm_mean_ci(storm, values, n_boot: int, ci: float, rng: np.random.Generator):
    """Mean of per-fix values and its percentile interval, resampling storms.

    Fixes of one storm are not independent, so the storms are the unit of the
    bootstrap (as in Figs. 4-6). NaN values are left out. Returns
    (mean, low, high, number of storms).
    """
    storm = np.asarray(storm)
    values = np.asarray(values, float)
    ok = np.isfinite(values)
    storm, values = storm[ok], values[ok]
    if values.size == 0:
        return np.nan, np.nan, np.nan, 0
    uniq, codes = np.unique(storm, return_inverse=True)
    k = uniq.size
    s_num = np.bincount(codes, weights=values, minlength=k)
    s_den = np.bincount(codes, minlength=k).astype(float)
    counts = rng.multinomial(k, np.full(k, 1.0 / k), size=n_boot)
    boot = (counts @ s_num) / (counts @ s_den)
    lo, hi = np.percentile(boot, [(100 - ci) / 2, 100 - (100 - ci) / 2])
    return float(values.mean()), float(lo), float(hi), int(k)
