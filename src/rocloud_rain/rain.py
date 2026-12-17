"""Rain of MSWEP 6 h inside the ROCLOUD footprint, by quadrant and ring.

For one fix, every grid cell within the radius of its own quadrant (r_ne,
r_nw, r_sw, r_se; quadrant from the great-circle bearing from the centre, as
in the land selection, D010) is assigned to a ring of width w by its
great-circle distance r: ring k holds k w <= r < (k + 1) w. Sums are weighted
by the cell area, so that rings of any latitude and the profile means are
area means. A spherical Earth is used, as in the selection: against the WGS84
geodesics of ROCLOUD the difference is below 0.5 %, a few km at 1000 km, far
below the ring width.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from rocloud_rain.geometry import EARTH_RADIUS_KM, bearing_deg, quadrant_index

KM_PER_DEG = np.pi * EARTH_RADIUS_KM / 180.0
FIELDS = ("area", "rain", "wet_area", "wet_rain", "ncell")


def cell_area_km2(lat: np.ndarray, dlat: float, dlon: float) -> np.ndarray:
    """Exact area of cells centred at lat on a sphere, km2."""
    lat = np.asarray(lat, float)
    phi1, phi2 = np.radians(lat - dlat / 2), np.radians(lat + dlat / 2)
    return EARTH_RADIUS_KM**2 * np.radians(dlon) * (np.sin(phi2) - np.sin(phi1))


@dataclass
class RingGrid:
    """Regular grid (lat ascending, lon ascending, degrees) and the ring set-up."""

    lat: np.ndarray
    lon: np.ndarray
    ring_width_km: float
    n_rings: int
    wet_mm: float

    def __post_init__(self):
        self.lat = np.asarray(self.lat, float)
        self.lon = np.asarray(self.lon, float)
        self.dlat = float(np.median(np.diff(self.lat)))
        self.dlon = float(np.median(np.diff(self.lon)))
        self.area = cell_area_km2(self.lat, self.dlat, self.dlon)

    def fix_rings(self, field, clat, clon, radii) -> dict[str, np.ndarray]:
        """Sums of one fix, each of shape (4, n_rings), quadrants as QUADRANTS.

        field: 2-D accumulation (lat, lon) in mm; NaN cells are left out.
        radii: r_ne, r_nw, r_sw, r_se in km.
        area      area of the cells (km2)
        rain      sum of accumulation x area (mm km2)
        wet_area  area of the cells with accumulation >= wet_mm
        wet_rain  rain of those cells
        ncell     number of cells
        """
        radii = np.asarray(radii, float)
        nq = 4 * self.n_rings
        out = {k: np.zeros(nq) for k in FIELDS}
        rmax = np.nanmax(radii) if np.isfinite(radii).any() else np.nan
        if not np.isfinite(rmax):
            return {k: v.reshape(4, self.n_rings) for k, v in out.items()}

        # box around the centre that contains the largest quadrant
        dlat_box = rmax / KM_PER_DEG + self.dlat
        coslat = max(np.cos(np.radians(min(abs(clat) + dlat_box, 89.0))), 1e-3)
        dlon_box = rmax / (KM_PER_DEG * coslat) + self.dlon
        j0, j1 = np.searchsorted(self.lat, [clat - dlat_box, clat + dlat_box])
        i0, i1 = np.searchsorted(self.lon, [clon - dlon_box, clon + dlon_box])
        if j0 >= j1 or i0 >= i1:
            return {k: v.reshape(4, self.n_rings) for k, v in out.items()}
        lat = self.lat[j0:j1, None]
        lon = self.lon[None, i0:i1]
        p = np.asarray(field[j0:j1, i0:i1], float)

        phi0, phi = np.radians(clat), np.radians(lat)
        dl = np.radians(lon - clon)
        a = (
            np.sin((phi - phi0) / 2) ** 2
            + np.cos(phi0) * np.cos(phi) * np.sin(dl / 2) ** 2
        )
        dist = 2 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0, 1)))
        q = quadrant_index(bearing_deg(clat, clon, lat, lon))
        ring = (dist // self.ring_width_km).astype(int)
        inside = (dist <= radii[q]) & np.isfinite(p) & (ring < self.n_rings)
        idx = (q * self.n_rings + ring)[inside]
        area = np.broadcast_to(self.area[j0:j1, None], p.shape)[inside]
        rain = p[inside]
        wet = rain >= self.wet_mm
        out["area"] = np.bincount(idx, weights=area, minlength=nq)
        out["rain"] = np.bincount(idx, weights=rain * area, minlength=nq)
        out["wet_area"] = np.bincount(idx[wet], weights=area[wet], minlength=nq)
        out["wet_rain"] = np.bincount(
            idx[wet], weights=(rain * area)[wet], minlength=nq
        )
        out["ncell"] = np.bincount(idx, minlength=nq).astype(float)
        return {k: v.reshape(4, self.n_rings) for k, v in out.items()}
