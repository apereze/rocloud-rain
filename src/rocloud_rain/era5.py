"""Reading the ERA5 GRIB files of scripts/descargar_era5.py.

Layout: {root}/{YYYY}/{MM}/{group}.grib, one file per group and month, 6-hourly.
Groups: sst (sst), wind (u, v at 850 and 200 hPa), vert (q, w at 1000-200 hPa),
vert_full (q, w at 1000-100 hPa, 0.25 degree, only the days with fixes).
"""

from __future__ import annotations

from collections import OrderedDict
from pathlib import Path

import numpy as np
import pandas as pd


def grib_path(root: str | Path, group: str, t: pd.Timestamp) -> Path:
    return Path(root) / f"{t.year:04d}" / f"{t.month:02d}" / f"{group}.grib"


def load_grib(path: Path, variables: list[str]) -> dict:
    """Whole GRIB file in memory as plain arrays.

    Returns {"time": DatetimeIndex, "lat": lat (as stored, usually north to
    south), "lon": lon in -180..180 ascending, "level": hPa or None, var:
    array (time, [level,] lat, lon)}. Dimensions of length one that cfgrib
    drops (a month with a single time) are restored.
    """
    import xarray as xr

    ds = xr.open_dataset(path, engine="cfgrib", backend_kwargs={"indexpath": ""})
    try:
        ren = {"latitude": "lat", "longitude": "lon", "isobaricInhPa": "level"}
        ds = ds.rename({k: v for k, v in ren.items() if k in ds.variables})
        out: dict = {}
        lon = ((ds["lon"].values + 180.0) % 360.0) - 180.0
        order = np.argsort(lon)
        out["lon"] = lon[order]
        out["lat"] = ds["lat"].values
        has_level = "level" in ds.variables and ds["level"].size > 0
        out["level"] = np.atleast_1d(ds["level"].values) if has_level else None
        for var in variables:
            da = ds[var]
            if "time" not in da.dims:
                da = da.expand_dims("time")
            dims = ["time"] + (["level"] if has_level else []) + ["lat", "lon"]
            if has_level and "level" not in da.dims:
                da = da.expand_dims("level")
            arr = da.transpose(*dims).values
            out[var] = np.take(arr, order, axis=-1).astype(np.float32)
        out["time"] = pd.DatetimeIndex(np.atleast_1d(ds["time"].values)).round("h")
    finally:
        ds.close()
    return out


class MonthCache:
    """Last few months of one group in memory (the fixes are read in time order)."""

    def __init__(self, root, group: str, variables: list[str], size: int = 3):
        self.root, self.group, self.variables = Path(root), group, variables
        self.size = size
        self._data: OrderedDict = OrderedDict()
        self.missing: set[Path] = set()

    def month(self, t: pd.Timestamp) -> dict | None:
        path = grib_path(self.root, self.group, t)
        if path in self._data:
            self._data.move_to_end(path)
            return self._data[path]
        if not path.exists():
            self.missing.add(path)
            return None
        data = load_grib(path, self.variables)
        self._data[path] = data
        if len(self._data) > self.size:
            self._data.popitem(last=False)
        return data

    def at(self, t: pd.Timestamp) -> tuple[dict, int] | None:
        """(month data, index of time t) or None when t is not in the files."""
        data = self.month(t)
        if data is None:
            return None
        hit = np.flatnonzero(data["time"] == t.round("h"))
        return (data, int(hit[0])) if hit.size else None
