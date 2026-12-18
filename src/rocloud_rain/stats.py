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


def permutation_trend(
    years: np.ndarray, values: np.ndarray, n_perm: int, rng: np.random.Generator
) -> tuple[float, float, float, float]:
    """OLS trend with an exact-size permutation test.

    The values are shuffled among the years n_perm times; p is two-sided,
    (1 + #{|b*| >= |b|}) / (1 + n_perm). Unlike the bootstrap of pairs it keeps
    its nominal false positive rate with short series (10-28 annual means).
    Returns (slope, p, ci_low, ci_high) with the 95 % OLS (t) interval.
    """
    from scipy import stats as st

    x = np.asarray(years, float)
    y = np.asarray(values, float)
    n = x.size
    if n < 3 or np.all(x == x[0]):
        return np.nan, np.nan, np.nan, np.nan
    xc = x - x.mean()
    sxx = (xc**2).sum()
    b = (xc * (y - y.mean())).sum() / sxx
    idx = np.argsort(rng.random((n_perm, n)), axis=1)
    bp = (y[idx] - y.mean()) @ xc / sxx
    p = (1 + np.sum(np.abs(bp) >= abs(b) - 1e-12)) / (1 + n_perm)
    resid = y - y.mean() - b * xc
    se = np.sqrt((resid**2).sum() / (n - 2) / sxx)
    half = st.t.ppf(0.975, n - 2) * se
    return float(b), float(p), float(b - half), float(b + half)


def ols_trend_p(years: np.ndarray, matrix: np.ndarray, min_years: int) -> np.ndarray:
    """Two-sided t-test p-value of the OLS trend of every row of matrix[row, year].

    NaN = no data that year; rows with fewer than min_years values give NaN.
    Vectorised, for the permutations of the field test.
    """
    from scipy import stats as st

    ok = np.isfinite(matrix)
    n = ok.sum(axis=1)
    x = np.where(ok, years[None, :].astype(float), 0.0)
    y = np.where(ok, matrix, 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mx, my = x.sum(1) / n, y.sum(1) / n
        sxx = (np.where(ok, x - mx[:, None], 0) ** 2).sum(1)
        sxy = (np.where(ok, (x - mx[:, None]) * (y - my[:, None]), 0)).sum(1)
        b = sxy / sxx
        res = np.where(ok, y - my[:, None] - b[:, None] * (x - mx[:, None]), 0)
        se = np.sqrt((res**2).sum(1) / (n - 2) / sxx)
        p = 2 * st.t.sf(np.abs(b / se), n - 2)
    p[(n < min_years) | ~np.isfinite(p)] = np.nan
    return p


def field_test(
    years: np.ndarray,
    matrix: np.ndarray,
    min_years: int,
    alpha_local: float,
    n_perm: int,
    rng: np.random.Generator,
) -> tuple[int, np.ndarray, float]:
    """Field significance of a map of trends (Livezey and Chen 1983).

    Statistic: number of cells with local p < alpha_local. Null distribution:
    the same random permutation of the years applied to every cell, which
    keeps the spatial correlation between cells. Returns (observed count,
    counts under the null, field p-value).
    """
    years = np.asarray(years)
    obs = int(np.nansum(ols_trend_p(years, matrix, min_years) < alpha_local))
    null = np.array(
        [
            np.nansum(
                ols_trend_p(rng.permutation(years), matrix, min_years) < alpha_local
            )
            for _ in range(n_perm)
        ]
    )
    return obs, null, float((1 + np.sum(null >= obs)) / (1 + n_perm))


def spearman_storm_ci(storm, x, y, n_boot: int, ci: float, rng: np.random.Generator):
    """Spearman correlation of per-fix x and y, interval resampling storms.

    Returns (rho, low, high, number of fixes). Pairs with NaN are left out.
    """
    from scipy import stats as st

    storm = np.asarray(storm)
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    storm, x, y = storm[ok], x[ok], y[ok]
    if x.size < 5:
        return np.nan, np.nan, np.nan, int(x.size)
    rho = st.spearmanr(x, y).statistic
    uniq, codes = np.unique(storm, return_inverse=True)
    members = [np.flatnonzero(codes == k) for k in range(uniq.size)]
    boot = []
    for _ in range(n_boot):
        idx = np.concatenate(
            [members[k] for k in rng.integers(0, uniq.size, uniq.size)]
        )
        boot.append(st.spearmanr(x[idx], y[idx]).statistic)
    lo, hi = np.nanpercentile(boot, [(100 - ci) / 2, 100 - (100 - ci) / 2])
    return float(rho), float(lo), float(hi), int(x.size)
