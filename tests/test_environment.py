import numpy as np
import pytest

from rocloud_rain.environment import (
    MeanField,
    annulus_shear,
    annulus_weights,
    map_extent,
    section_x_km,
    subgrid,
    zonal_section,
)


def test_subgrid_descending_lat():
    lat = np.arange(40, -0.5, -1.0)  # ERA5: north to south
    lon = np.arange(-140, -54.5, 1.0)
    rows, cols = subgrid(lat, lon, map_extent([-92, -88, 19, 23], 5))
    assert lat[rows][0] == 28 and lat[rows][-1] == 14
    assert lon[cols][0] == -97 and lon[cols][-1] == -83
    with pytest.raises(ValueError):
        subgrid(lat, lon, (10, 20, 50, 60))


def test_mean_field_ignores_nan():
    m = MeanField((2,))
    m.add(np.array([1.0, np.nan]))
    m.add(np.array([3.0, np.nan]))
    out = m.mean()
    assert out[0] == 2.0 and np.isnan(out[1]) and m.n.tolist() == [2, 0]


def test_annulus_shear_removes_symmetric_vortex():
    lat = np.arange(10, 30.01, 0.25)
    lon = np.arange(-100, -80.01, 0.25)
    la, lo = np.meshgrid(lat, lon, indexing="ij")
    w = annulus_weights(lat, lon, 20.0, -90.0, 200, 800)
    # cyclonic vortex at 850 hPa (zero mean in the annulus) + uniform 10 m/s
    # westerly shear between 850 and 200 hPa
    dy, dx = la - 20.0, (lo + 90.0) * np.cos(np.radians(20))
    r = np.hypot(dx, dy) + 1e-9
    vt = 20 * np.exp(-r / 3)
    u850, v850 = -vt * dy / r, vt * dx / r
    u200, v200 = u850 + 10.0, v850.copy()
    assert annulus_shear(u200, v200, u850, v850, w) == pytest.approx(10.0, abs=0.3)


def test_zonal_section_distances():
    lat = np.array([18.0, 19.0, 20.0])
    lon = np.arange(-100, -79.99, 0.25)
    # field = longitude, so the section gives back the longitude of each x
    field = np.broadcast_to(lon, (2, lat.size, lon.size)).astype(float)
    x = section_x_km(500, 25)
    sec = zonal_section(field, lat, lon, 19.2, -90.0, x)
    km_per_deg = 6371.0088 * np.cos(np.radians(19.2)) * np.pi / 180
    assert sec.shape == (2, x.size)
    assert sec[0, x.size // 2] == pytest.approx(-90.0)
    assert sec[1, -1] == pytest.approx(-90.0 + 500 / km_per_deg, abs=1e-6)
    # a centre near the edge leaves NaN beyond the grid
    assert np.isnan(zonal_section(field, lat, lon, 19.0, -99.0, x)[0, 0])
