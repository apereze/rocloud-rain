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
FIELDS = ("area", "rain", "wet_area", "wet_rain", "ncell", "land_area", "land_rain")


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
    land: np.ndarray | None = None  # (lat, lon) True over land; None: no land sums

    def __post_init__(self):
        self.lat = np.asarray(self.lat, float)
        self.lon = np.asarray(self.lon, float)
        self.dlat = float(np.median(np.diff(self.lat)))
        self.dlon = float(np.median(np.diff(self.lon)))
        self.area = cell_area_km2(self.lat, self.dlat, self.dlon)

    def fix_cells(self, field, clat, clon, radii):
        """Cells of one fix inside the footprint, within a box around the centre.

        Returns None when nothing is inside, else a dict with the box slices
        (rows, cols) and, on the box, inside (bool), quadrant index q, ring
        index, accumulation p (mm) and cell area (km2).
        """
        radii = np.asarray(radii, float)
        if not np.isfinite(radii).any():
            return None
        rmax = np.nanmax(radii)
        # box around the centre that contains the largest quadrant
        dlat_box = rmax / KM_PER_DEG + self.dlat
        coslat = max(np.cos(np.radians(min(abs(clat) + dlat_box, 89.0))), 1e-3)
        dlon_box = rmax / (KM_PER_DEG * coslat) + self.dlon
        j0, j1 = np.searchsorted(self.lat, [clat - dlat_box, clat + dlat_box])
        i0, i1 = np.searchsorted(self.lon, [clon - dlon_box, clon + dlon_box])
        if j0 >= j1 or i0 >= i1:
            return None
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
        return {
            "rows": slice(j0, j1),
            "cols": slice(i0, i1),
            "inside": inside,
            "q": q,
            "ring": ring,
            "p": p,
            "area": np.broadcast_to(self.area[j0:j1, None], p.shape),
            "land": (
                self.land[j0:j1, i0:i1]
                if self.land is not None
                else np.zeros(p.shape, bool)
            ),
        }

    def fix_rings(self, field, clat, clon, radii, cells=None) -> dict[str, np.ndarray]:
        """Sums of one fix, each of shape (4, n_rings), quadrants as QUADRANTS.

        field: 2-D accumulation (lat, lon) in mm; NaN cells are left out.
        radii: r_ne, r_nw, r_sw, r_se in km. cells: result of fix_cells, if
        already computed.
        area      area of the cells (km2)
        rain      sum of accumulation x area (mm km2)
        wet_area  area of the cells with accumulation >= wet_mm
        wet_rain  rain of those cells
        ncell     number of cells
        land_area, land_rain  area and rain of the cells over land (RingGrid.land)
        """
        nq = 4 * self.n_rings
        out = {k: np.zeros(nq) for k in FIELDS}
        c = cells if cells is not None else self.fix_cells(field, clat, clon, radii)
        if c is not None:
            inside = c["inside"]
            idx = (c["q"] * self.n_rings + c["ring"])[inside]
            area = c["area"][inside]
            rain = c["p"][inside]
            wet = rain >= self.wet_mm
            out["area"] = np.bincount(idx, weights=area, minlength=nq)
            out["rain"] = np.bincount(idx, weights=rain * area, minlength=nq)
            out["wet_area"] = np.bincount(idx[wet], weights=area[wet], minlength=nq)
            out["wet_rain"] = np.bincount(
                idx[wet], weights=(rain * area)[wet], minlength=nq
            )
            out["ncell"] = np.bincount(idx, minlength=nq).astype(float)
            land = c["land"][inside]
            out["land_area"] = np.bincount(idx[land], weights=area[land], minlength=nq)
            out["land_rain"] = np.bincount(
                idx[land], weights=(rain * area)[land], minlength=nq
            )
        return {k: v.reshape(4, self.n_rings) for k, v in out.items()}


class SeasonGrid:
    """Footprint rain of many fixes summed on the MSWEP grid, by season.

    For each season: rain = sum of accumulation x area (mm km2), area (km2) and
    cover (number of fixes) of the cells inside the footprint of the quadrants
    that are used (quadrants.main, D016). rain / area / 6 h is the mean rate of
    the cell while it is under a TC footprint.
    """

    def __init__(self, grid: RingGrid, seasons: dict[str, list[int]]):
        self.names = list(seasons)
        self.month_to_season = {
            m: k for k, months in enumerate(seasons.values()) for m in months
        }
        shape = (len(self.names), grid.lat.size, grid.lon.size)
        self.rain = np.zeros(shape)
        self.area = np.zeros(shape)
        self.cover = np.zeros(shape, np.int32)

    def add(self, cells, month: int, use_quadrant) -> None:
        """Add one fix; use_quadrant: 4 booleans in the order of QUADRANTS."""
        k = self.month_to_season.get(month)
        if cells is None or k is None:
            return
        use = cells["inside"] & np.asarray(use_quadrant, bool)[cells["q"]]
        box = (k, cells["rows"], cells["cols"])
        a = np.where(use, cells["area"], 0.0)
        self.rain[box] += np.where(use, cells["p"], 0.0) * a
        self.area[box] += a
        self.cover[box] += use
