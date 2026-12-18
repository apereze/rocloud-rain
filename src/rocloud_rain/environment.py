"""Composites of the environment of the TCs by region (Figs. 8-10).

Numerical core only (no file access): sub-grids of the map of each region,
running means, the environmental shear in an annulus around the centre and the
zonal cross section through the centre. The readers of ERA5 and GLORYS are in
`rocloud_rain.era5` and in workflow/06_mld.py.
"""

from __future__ import annotations

import numpy as np

from rocloud_rain.geometry import EARTH_RADIUS_KM, great_circle_km


def map_extent(box, buffer_deg: float) -> tuple[float, float, float, float]:
    """Map of a region: its box [lon0, lon1, lat0, lat1] widened by buffer_deg."""
    x0, x1, y0, y1 = box
    return (x0 - buffer_deg, x1 + buffer_deg, y0 - buffer_deg, y1 + buffer_deg)


def subgrid(lat: np.ndarray, lon: np.ndarray, extent) -> tuple[slice, slice]:
    """Index slices of the rows (lat) and columns (lon) inside extent.

    lat may be ascending or descending; lon ascending.
    """
    x0, x1, y0, y1 = extent
    rows = np.flatnonzero((lat >= y0 - 1e-6) & (lat <= y1 + 1e-6))
    cols = np.flatnonzero((lon >= x0 - 1e-6) & (lon <= x1 + 1e-6))
    if rows.size == 0 or cols.size == 0:
        raise ValueError(f"extent {extent} outside the grid")
    return slice(rows[0], rows[-1] + 1), slice(cols[0], cols[-1] + 1)


class MeanField:
    """Running mean of 2-D or 3-D fields that may hold NaN (land, missing)."""

    def __init__(self, shape):
        self.sum = np.zeros(shape)
        self.n = np.zeros(shape, dtype=np.int64)

    def add(self, field: np.ndarray) -> None:
        ok = np.isfinite(field)
        self.sum[ok] += field[ok]
        self.n += ok

    def mean(self, min_n: int = 1) -> np.ndarray:
        with np.errstate(invalid="ignore", divide="ignore"):
            out = self.sum / self.n
        out[self.n < min_n] = np.nan
        return out


def annulus_weights(lat, lon, lat_c, lon_c, r0_km, r1_km) -> np.ndarray:
    """Area weights (cos lat) of the grid points between r0 and r1 km of the centre."""
    la, lo = np.meshgrid(lat, lon, indexing="ij")
    d = great_circle_km(lat_c, lon_c, la, lo)
    return np.where((d >= r0_km) & (d <= r1_km), np.cos(np.radians(la)), 0.0)


def annulus_shear(u_hi, v_hi, u_lo, v_lo, weights) -> float:
    """Shear of the annulus-mean winds |V_hi - V_lo| (m/s), as SHIPS.

    The winds are averaged in the annulus first (vector means) and the
    difference is taken after, so the vortex itself cancels out.
    """
    w = np.where(np.isfinite(u_hi) & np.isfinite(u_lo), weights, 0.0)
    if w.sum() == 0:
        return np.nan

    def mean(f):
        return np.nansum(f * w) / w.sum()

    return float(np.hypot(mean(u_hi) - mean(u_lo), mean(v_hi) - mean(v_lo)))


def section_x_km(half_width_km: float, step_km: float) -> np.ndarray:
    """Distances of the cross section, west negative, east positive."""
    n = int(round(half_width_km / step_km))
    return np.arange(-n, n + 1) * step_km


def zonal_section(field, lat, lon, lat_c, lon_c, x_km) -> np.ndarray:
    """Cross section along the parallel of the centre: field[level, x].

    field[level, lat, lon]; the row is the nearest to lat_c and the distance of
    each column to the centre is measured along that parallel at lat_c
    (R cos(lat_c) dlon). Points beyond the grid are NaN.
    """
    j = int(np.argmin(np.abs(lat - lat_c)))
    xs = EARTH_RADIUS_KM * np.cos(np.radians(lat_c)) * np.radians(lon - lon_c)
    order = np.argsort(xs)
    xs = xs[order]
    rows = field[:, j, :][:, order]
    out = np.full((field.shape[0], x_km.size), np.nan)
    inside = (x_km >= xs[0]) & (x_km <= xs[-1])
    for k in range(field.shape[0]):
        out[k, inside] = np.interp(x_km[inside], xs, rows[k])
    return out
