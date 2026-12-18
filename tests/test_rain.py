import numpy as np
import pytest

from rocloud_rain.rain import RingGrid, cell_area_km2

LAT = np.arange(5.05, 35.0, 0.1)
LON = np.arange(-139.95, -60.0, 0.1)


@pytest.fixture(scope="module")
def grid():
    return RingGrid(LAT, LON, ring_width_km=50, n_rings=60, wet_mm=0.25)


def test_cell_area_band():
    # cells of 1 x 1 degree spanning the whole globe add up to 4 pi R^2
    lat = np.arange(-89.5, 90.0, 1.0)
    total = cell_area_km2(lat, 1.0, 1.0).sum() * 360
    assert total == pytest.approx(4 * np.pi * 6371.0088**2, rel=1e-9)


def test_uniform_field(grid):
    field = np.full((LAT.size, LON.size), 6.0)
    s = grid.fix_rings(field, 20.0, -100.0, [500.0] * 4)
    assert s["area"].sum() == pytest.approx(np.pi * 500**2, rel=0.01)
    assert s["rain"].sum() / s["area"].sum() == pytest.approx(6.0)
    # rings beyond the radius are empty; ring 9 (450-500 km) is not
    assert s["area"][:, 10:].sum() == 0 and (s["area"][:, 9] > 0).all()
    assert s["wet_area"].sum() == pytest.approx(s["area"].sum())


def test_quadrants(grid):
    field = np.where(LON[None, :] > -100.0, 6.0, 0.0) * np.ones((LAT.size, 1))
    s = grid.fix_rings(field, 20.0, -100.0, [300.0, 100.0, 100.0, 100.0])
    ne, nw, sw, se = s["area"].sum(axis=1)
    assert ne == pytest.approx(np.pi * 300**2 / 4, rel=0.02)
    assert nw == pytest.approx(np.pi * 100**2 / 4, rel=0.05)
    rain = s["rain"].sum(axis=1)
    assert rain[1] == 0 and rain[2] == 0 and rain[0] > 0 and rain[3] > 0
    # dry cells are not wet
    assert s["wet_area"][1].sum() == 0


def test_nan_and_missing(grid):
    field = np.full((LAT.size, LON.size), np.nan)
    s = grid.fix_rings(field, 20.0, -100.0, [300.0] * 4)
    assert s["area"].sum() == 0
    s = grid.fix_rings(np.ones((LAT.size, LON.size)), 20.0, -100.0, [np.nan] * 4)
    assert s["ncell"].sum() == 0


def test_season_grid(grid):
    from rocloud_rain.rain import SeasonGrid

    sg = SeasonGrid(grid, {"MJ": [5, 6], "JAS": [7, 8, 9], "ON": [10, 11]})
    field = np.full((LAT.size, LON.size), 6.0)
    cells = grid.fix_cells(field, 20.0, -100.0, [300.0] * 4)
    sg.add(cells, 8, [True, False, False, False])  # only NE, season JAS
    sg.add(cells, 12, [True] * 4)  # December: no season, ignored
    assert sg.area[0].sum() == 0 and sg.area[2].sum() == 0
    assert sg.area[1].sum() == pytest.approx(np.pi * 300**2 / 4, rel=0.02)
    rate = sg.rain[1].sum() / sg.area[1].sum() / 6
    assert rate == pytest.approx(1.0)
    # NE only: no cell west of the centre or south of it is covered
    j, i = np.nonzero(sg.cover[1])
    assert (LON[i] >= -100.05).all() and (LAT[j] >= 19.95).all()


def test_land_sums():
    land = np.zeros((LAT.size, LON.size), bool)
    land[:, LON > -100.0] = True  # land east of 100W
    g = RingGrid(LAT, LON, ring_width_km=50, n_rings=60, wet_mm=0.25, land=land)
    s = g.fix_rings(np.full((LAT.size, LON.size), 6.0), 20.0, -100.0, [300.0] * 4)
    ne, nw, sw, se = s["land_area"].sum(axis=1)
    assert nw == 0 and sw == 0 and ne > 0 and se > 0
    assert s["land_area"].sum() == pytest.approx(s["area"].sum() / 2, rel=0.02)
    assert s["land_rain"].sum() == pytest.approx(6.0 * s["land_area"].sum())


def test_grid_mask():
    from rocloud_rain.geometry import LandMask

    square = np.array([[-101, 19], [-99, 19], [-99, 21], [-101, 21], [-101, 19]])
    mask = LandMask([square]).grid_mask(LAT, LON)
    j, i = np.nonzero(mask)
    assert LAT[j].min() > 19 and LAT[j].max() < 21 and LON[i].min() > -101
    assert mask.sum() == 20 * 20


def test_wet_percentile():
    from rocloud_rain.extremes import wet_percentile

    rng = np.random.default_rng(0)
    x = np.zeros((1000, 2, 3), np.float32)
    x[:500] = rng.exponential(5.0, (500, 2, 3))  # half the windows wet
    x[:, 1, 2] = 0.0  # a cell that never rains
    x[10, 0, 0] = np.nan  # a missing window
    p, n = wet_percentile(x, 0.25, 95)
    wet = x[:, 0, 1][x[:, 0, 1] >= 0.25]
    assert p[0, 1] == pytest.approx(
        np.percentile(wet, 95, method="median_unbiased"), rel=1e-6
    )
    assert n[1, 2] == 0 and np.isnan(p[1, 2])
    assert n[0, 0] == (x[:, 0, 0] >= 0.25).sum()


def test_fix_extremes():
    from rocloud_rain.extremes import fix_extremes

    land = np.zeros((LAT.size, LON.size), bool)
    land[:, LON > -100.0] = True
    g = RingGrid(LAT, LON, ring_width_km=50, n_rings=60, wet_mm=0.25, land=land)
    field = np.where(LAT[:, None] > 20.0, 10.0, 1.0) * np.ones((1, LON.size))
    thr = np.stack([np.full(field.shape, 5.0), np.full(field.shape, np.nan)])
    c = g.fix_cells(field, 20.0, -100.0, [300.0] * 4)
    e = fix_extremes(c, thr, 60)
    ne, nw, sw, se = e["all"][0].sum(axis=1)
    assert ne > 0 and nw > 0 and sw == 0 and se == 0  # extremes only north of 20N
    assert e["land"][0][1].sum() == 0 and e["land"][0][0].sum() > 0  # land east
    assert e["all"][1].sum() == 0  # NaN threshold never counts
    assert fix_extremes(None, thr, 60)["all"].sum() == 0
