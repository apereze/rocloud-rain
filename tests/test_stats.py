import numpy as np

from rocloud_rain.stats import bootstrap_trend, fdr_bh


def test_bootstrap_trend_strong_and_null():
    rng = np.random.default_rng(1)
    years = np.arange(1998, 2026)
    trend = 2.0 * (years - years[0]) + rng.normal(0, 3, years.size)
    slope, p, lo, hi = bootstrap_trend(years, trend, 2000, rng)
    assert abs(slope - 2.0) < 0.3 and p < 0.01 and lo < slope < hi
    # without trend the p-values are roughly uniform: few below 0.10
    ps = [
        bootstrap_trend(years, rng.normal(0, 1, years.size), 500, rng)[1]
        for _ in range(200)
    ]
    assert 0.03 < np.mean(np.array(ps) < 0.10) < 0.20


def test_bootstrap_trend_degenerate():
    rng = np.random.default_rng(0)
    assert np.isnan(bootstrap_trend([2000, 2001], [1, 2], 100, rng)[0])
    assert np.isnan(bootstrap_trend([2000, 2000, 2000], [1, 2, 3], 100, rng)[0])


def test_fdr_bh():
    # BH with alpha 0.10 and N = 5: limits 0.02, 0.04, 0.06, 0.08, 0.10
    p = np.array([0.001, 0.03, 0.05, 0.5, np.nan, 0.9])
    sig, p_fdr = fdr_bh(p, 0.10)
    assert p_fdr == 0.05
    assert sig.tolist() == [True, True, True, False, False, False]
    sig, p_fdr = fdr_bh(np.array([0.2, 0.5]), 0.10)
    assert p_fdr == 0.0 and not sig.any()


def test_storm_mean_ci():
    from rocloud_rain.stats import storm_mean_ci

    rng = np.random.default_rng(0)
    storm = np.repeat(np.arange(40), 5)
    values = np.repeat(rng.normal(10, 2, 40), 5)
    values[0] = np.nan
    mean, lo, hi, k = storm_mean_ci(storm, values, 2000, 95, rng)
    assert k == 40 and lo < mean < hi and hi - lo < 2.0


def test_permutation_trend_nominal_rate():
    from rocloud_rain.stats import permutation_trend

    rng = np.random.default_rng(5)
    years = np.arange(2010, 2022)  # 12 annual means
    ps = [
        permutation_trend(years, rng.normal(0, 1, 12), 500, rng)[1] for _ in range(300)
    ]
    assert 0.05 < np.mean(np.array(ps) < 0.10) < 0.15
    slope, p, lo, hi = permutation_trend(years, 3 * (years - 2010.0), 500, rng)
    assert abs(slope - 3) < 1e-9 and p < 0.01


def test_ols_trend_p_and_field_test():
    from scipy import stats as st

    from rocloud_rain.stats import field_test, ols_trend_p

    rng = np.random.default_rng(2)
    years = np.arange(1998, 2026)
    m = rng.normal(0, 1, (40, years.size))
    m[0, :5] = np.nan
    m[1, 3:] = np.nan  # 3 years only
    p = ols_trend_p(years, m, 10)
    ok = np.isfinite(m[0])
    assert np.isclose(p[0], st.linregress(years[ok], m[0, ok]).pvalue)
    assert np.isnan(p[1])
    obs, null, pf = field_test(years, m, 10, 0.10, 200, rng)
    assert pf > 0.05  # no trend anywhere
    m[:20] += 0.15 * (years - 2011.5)  # strong trend in half of the cells
    obs, null, pf = field_test(years, m, 10, 0.10, 200, rng)
    assert obs > np.percentile(null, 99) and pf < 0.01


def test_spearman_storm_ci():
    from rocloud_rain.stats import spearman_storm_ci

    rng = np.random.default_rng(4)
    storm = np.repeat(np.arange(60), 4)
    x = rng.normal(size=storm.size)
    y = x + rng.normal(scale=0.5, size=storm.size)
    rho, lo, hi, n = spearman_storm_ci(storm, x, y, 300, 95, rng)
    assert n == 240 and lo < rho < hi and rho > 0.7


def test_best_corner_and_fill_nan():
    from rocloud_rain.mapstyle import best_corner, fill_nan

    lat = np.arange(10, 20.1, 1.0)  # south to north
    f = np.ones((11, 11))
    f[-4:, -4:] = np.nan  # land in the north-east
    assert best_corner(f, lat) == "upper right"
    assert best_corner(f[::-1], lat[::-1]) == "upper right"
    assert np.isnan(fill_nan(f, 1)).sum() == 9 and not np.isnan(fill_nan(f, 5)).any()
