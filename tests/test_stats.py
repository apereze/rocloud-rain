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
