"""Distances on the sphere and the land mask of the storm selection.

The selection asks whether the storm footprint reaches land: the four quadrant
sectors of radii r_ne, r_nw, r_sw, r_se (main) or the circle of radius Rp
(comparison). A spherical Earth (mean radius 6371.0088 km) is enough: against
the WGS84 geodesics of ROCLOUD the difference is below 0.5 %. Rainfall rings and
masks use geodesic distances (pyproj) in their own module.
"""

from __future__ import annotations

import numpy as np
from matplotlib.path import Path as MplPath
from scipy.spatial import cKDTree

EARTH_RADIUS_KM = 6371.0088
QUADRANTS = ("ne", "nw", "sw", "se")  # order of the letters of radius_source


def unit_vectors(lat, lon) -> np.ndarray:
    """Points on the unit sphere, shape (n, 3)."""
    phi, lam = np.radians(np.asarray(lat, float)), np.radians(np.asarray(lon, float))
    return np.column_stack(
        [np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)]
    )


def bearing_deg(lat1, lon1, lat2, lon2) -> np.ndarray:
    """Initial great-circle bearing from point 1 to point 2, degrees in [0, 360)."""
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dl = np.radians(np.asarray(lon2) - np.asarray(lon1))
    y = np.sin(dl) * np.cos(p2)
    x = np.cos(p1) * np.sin(p2) - np.sin(p1) * np.cos(p2) * np.cos(dl)
    return np.degrees(np.arctan2(y, x)) % 360.0


def quadrant_index(bearing) -> np.ndarray:
    """Index in QUADRANTS: NE [0, 90), SE [90, 180), SW [180, 270), NW [270, 360)."""
    sector = (np.asarray(bearing) // 90).astype(int) % 4  # 0 NE, 1 SE, 2 SW, 3 NW
    return np.array([0, 3, 2, 1])[sector]


def great_circle_km(lat1, lon1, lat2, lon2) -> np.ndarray:
    """Great-circle distance (haversine), km."""
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dp, dl = p2 - p1, np.radians(np.asarray(lon2) - np.asarray(lon1))
    a = np.sin(dp / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


class LandMask:
    """Land polygons as vertices (distance) and paths (containment).

    polygons: list of (n, 2) arrays of (lon, lat), exterior rings only (holes
    such as lakes count as land, which does not matter for the selection).
    """

    def __init__(self, polygons: list[np.ndarray], names: list[str] | None = None):
        self.paths = [MplPath(np.asarray(p, float)) for p in polygons]
        vertices = np.vstack([np.asarray(p, float) for p in polygons])
        self._lon, self._lat = vertices[:, 0], vertices[:, 1]
        self._tree = cKDTree(unit_vectors(self._lat, self._lon))
        self.names = sorted(set(names)) if names else []
        self.dropped: list[dict] = []  # polygon parts left out by load_land

    def distance_km(self, lat, lon) -> np.ndarray:
        """Distance from each point to the nearest land vertex, km."""
        chord, _ = self._tree.query(unit_vectors(lat, lon))
        return 2 * EARTH_RADIUS_KM * np.arcsin(np.clip(chord / 2, 0, 1))

    def contains(self, lat, lon) -> np.ndarray:
        pts = np.column_stack([np.asarray(lon, float), np.asarray(lat, float)])
        inside = np.zeros(len(pts), bool)
        for path in self.paths:
            (x0, y0), (x1, y1) = path.vertices.min(axis=0), path.vertices.max(axis=0)
            box = (
                (pts[:, 0] >= x0)
                & (pts[:, 0] <= x1)
                & (pts[:, 1] >= y0)
                & (pts[:, 1] <= y1)
                & ~inside
            )
            if box.any():
                inside[box] = path.contains_points(pts[box])
        return inside

    def grid_mask(self, lat, lon) -> np.ndarray:
        """Mask (lat, lon) of a regular grid: True where the cell centre is land."""
        glon, glat = np.meshgrid(np.asarray(lon, float), np.asarray(lat, float))
        return self.contains(glat.ravel(), glon.ravel()).reshape(glat.shape)

    def circle_touches(self, lat, lon, radius_km) -> np.ndarray:
        """True where the circle reaches land: centre on land or a vertex inside.

        NaN radius -> False. Vertices of Natural Earth 10m are about 1 km apart,
        so the error at the coast is of that order.
        """
        radius = np.asarray(radius_km, float)
        ok = np.isfinite(radius)
        out = np.zeros(radius.shape, bool)
        lat, lon = np.asarray(lat, float)[ok], np.asarray(lon, float)[ok]
        out[ok] = self.contains(lat, lon) | (self.distance_km(lat, lon) <= radius[ok])
        return out

    def quadrants_touch(self, lat, lon, radii) -> tuple[np.ndarray, np.ndarray]:
        """Which quadrant sectors reach land.

        radii: (n, 4) in the order of QUADRANTS (r_ne, r_nw, r_sw, r_se), km.
        Returns (centre_on_land (n,), touch (n, 4)). A land vertex counts for the
        quadrant of its bearing from the centre when its distance is within that
        quadrant's radius. Rows with any NaN radius give False everywhere.
        """
        lat, lon = np.asarray(lat, float), np.asarray(lon, float)
        radii = np.asarray(radii, float)
        n = len(lat)
        touch = np.zeros((n, 4), bool)
        ok = np.isfinite(radii).all(axis=1)
        centre = np.zeros(n, bool)
        centre[ok] = self.contains(lat[ok], lon[ok])
        rmax = np.where(ok, np.nan_to_num(radii).max(axis=1), 0.0)
        chord = 2 * np.sin(rmax / (2 * EARTH_RADIUS_KM))
        centres = unit_vectors(lat, lon)
        for i in np.flatnonzero(ok):
            idx = self._tree.query_ball_point(centres[i], chord[i])
            if not idx:
                continue
            idx = np.asarray(idx)
            vlat, vlon = self._lat[idx], self._lon[idx]
            dist = great_circle_km(lat[i], lon[i], vlat, vlon)
            q = quadrant_index(bearing_deg(lat[i], lon[i], vlat, vlon))
            hit = dist <= radii[i, q]
            touch[i] = np.bincount(q[hit], minlength=4) > 0
        return centre, touch


def _keep_parts(name, parts, land_cfg) -> tuple[list, list[dict]]:
    """Parts of one country kept by the island rule, and those dropped.

    Countries in continental_admin keep their largest part (the mainland) and
    the parts whose nearest vertex is within max_island_distance_km of it; all
    other countries keep every part.
    """
    if name not in land_cfg.get("continental_admin", []):
        return list(parts), []
    parts = sorted(parts, key=lambda g: g.area, reverse=True)
    main = np.asarray(parts[0].exterior.coords)
    tree = cKDTree(unit_vectors(main[:, 1], main[:, 0]))
    kept, dropped = [parts[0]], []
    for part in parts[1:]:
        xy = np.asarray(part.exterior.coords)
        chord, _ = tree.query(unit_vectors(xy[:, 1], xy[:, 0]))
        d = 2 * EARTH_RADIUS_KM * np.arcsin(np.clip(chord.min() / 2, 0, 1))
        if d <= land_cfg["max_island_distance_km"]:
            kept.append(part)
        else:
            c = part.centroid
            dropped.append(
                {"admin": name, "lon": c.x, "lat": c.y, "distance_km": round(d)}
            )
    return kept, dropped


def load_land(cfg: dict) -> LandMask:
    """Land of the configured subregions from Natural Earth 10m admin 0.

    Countries in exclude_admin are left out; remote islands of the continental
    countries are left out by _keep_parts. The dropped parts are in .dropped.
    """
    import geopandas as gpd

    shp = cfg["paths"].get("land_shapefile")
    if not shp:
        from cartopy.io import shapereader  # downloads once to the cartopy data dir

        shp = shapereader.natural_earth("10m", "cultural", "admin_0_countries")
    world = gpd.read_file(shp)
    land = cfg["land"]
    keep = world["SUBREGION"].isin(land["subregions"]) | world["ADMIN"].isin(
        land["include_admin"]
    )
    keep &= ~world["ADMIN"].isin(land.get("exclude_admin", []))
    polygons, names, dropped = [], [], []
    for name, geom in zip(
        world.loc[keep, "ADMIN"], world.loc[keep, "geometry"], strict=True
    ):
        parts = geom.geoms if geom.geom_type == "MultiPolygon" else [geom]
        kept, out = _keep_parts(name, parts, land)
        dropped += out
        for part in kept:
            polygons.append(np.asarray(part.exterior.coords))
            names.append(name)
    mask = LandMask(polygons, names)
    mask.dropped = dropped
    return mask
