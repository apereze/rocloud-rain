"""Distances on the sphere and the land mask of the storm selection.

The selection only asks whether a circle of radius Rp reaches land, so a
spherical Earth (mean radius 6371.0088 km) is enough: against the WGS84
geodesics of ROCLOUD the difference is below 0.5 %. Rainfall rings and masks
use geodesic distances (pyproj) in their own module.
"""

from __future__ import annotations

import numpy as np
from matplotlib.path import Path as MplPath
from scipy.spatial import cKDTree

EARTH_RADIUS_KM = 6371.0088


def unit_vectors(lat, lon) -> np.ndarray:
    """Points on the unit sphere, shape (n, 3)."""
    phi, lam = np.radians(np.asarray(lat, float)), np.radians(np.asarray(lon, float))
    return np.column_stack(
        [np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)]
    )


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
        self._tree = cKDTree(unit_vectors(vertices[:, 1], vertices[:, 0]))
        self.names = sorted(set(names)) if names else []

    def distance_km(self, lat, lon) -> np.ndarray:
        """Distance from each point to the nearest land vertex, km."""
        chord, _ = self._tree.query(unit_vectors(lat, lon))
        return 2 * EARTH_RADIUS_KM * np.arcsin(np.clip(chord / 2, 0, 1))

    def contains(self, lat, lon) -> np.ndarray:
        pts = np.column_stack([np.asarray(lon, float), np.asarray(lat, float)])
        inside = np.zeros(len(pts), bool)
        for path in self.paths:
            inside |= path.contains_points(pts)
        return inside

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


def load_land(cfg: dict) -> LandMask:
    """Countries of the configured subregions from Natural Earth 10m admin 0."""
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
    polygons, names = [], []
    for name, geom in zip(
        world.loc[keep, "ADMIN"], world.loc[keep, "geometry"], strict=True
    ):
        parts = geom.geoms if geom.geom_type == "MultiPolygon" else [geom]
        for part in parts:
            polygons.append(np.asarray(part.exterior.coords))
            names.append(name)
    return LandMask(polygons, names)
