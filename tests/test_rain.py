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
