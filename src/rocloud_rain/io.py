"""Readers: ROCLOUD 3.0.0 fixes and IBTrACS v04r01 status."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

KT_TO_MS = 0.514444  # 1 kt in m/s (as used by the ROCLOUD production)

QUADRANT_COLUMNS = ["r_ne", "r_nw", "r_sw", "r_se"]


def basin_of(storm_id: pd.Series) -> pd.Series:
    """NA for AL storms, EP for EP and CP storms (CP is in the EP file of ROCLOUD)."""
    prefix = storm_id.str[:2]
    return prefix.map({"AL": "NA", "EP": "EP", "CP": "EP"})


def read_fixes(path: str | Path) -> pd.DataFrame:
    """ROCLOUD 3.0.0 table of fixes (rocloud_fixes.csv) with derived columns.

    Adds basin, vmax_kt (best-track winds are multiples of 5 kt, so rounding
    vmax_ms / 0.514444 recovers them exactly) and has_radii.
    """
    df = pd.read_csv(path, parse_dates=["time"])
    df["basin"] = basin_of(df["storm_id"])
    df["vmax_kt"] = np.round(df["vmax_ms"] / KT_TO_MS).astype("Int64")
    df["has_radii"] = df[QUADRANT_COLUMNS + ["r_mean"]].notna().all(axis=1)
    return df


def read_flagged_fixes(path: str | Path) -> pd.DataFrame:
    """data/processed/fixes.csv of step 01.

    Only empty cells are missing: the default reader would turn the basin
    label "NA" (North Atlantic) into NaN.
    """
    return pd.read_csv(
        path,
        parse_dates=["time"],
        keep_default_na=False,
        na_values=[""],
        low_memory=False,
    )


def _text(values: np.ndarray) -> np.ndarray:
    """Bytes or str array -> stripped str array (NetCDF chars arrive as bytes)."""
    flat = values.ravel()
    out = [
        v.decode("utf-8", "ignore") if isinstance(v, bytes) else str(v) for v in flat
    ]
    return np.array([s.strip() for s in out], dtype=object).reshape(values.shape)


def _per_record(atcf: np.ndarray, shape: tuple[int, ...]) -> np.ndarray:
    """ATCF identifier of every record, shape (storm, date_time).

    In IBTrACS v04r01 usa_atcf_id is stored per record (storm, date_time);
    a per-storm array (storm,) is also accepted and repeated along date_time.
    Per-record values keep both identifiers of storms that cross basins.
    """
    if atcf.shape == shape:
        return atcf
    if atcf.ndim == 1 and atcf.shape[0] == shape[0]:
        return np.broadcast_to(atcf[:, None], shape)
    raise ValueError(f"usa_atcf_id shape {atcf.shape} does not match {shape}")


def read_ibtracs_status(ibtracs_dir: str | Path) -> pd.DataFrame:
    """usa_status of every IBTrACS record: storm_id (ATCF), time, usa_status.

    Reads IBTrACS.NA.v04r01.nc and IBTrACS.EP.v04r01.nc (the files of the
    ROCLOUD production). Records without ATCF identifier or time are dropped.
    """
    import xarray as xr

    parts = []
    for basin in ("NA", "EP"):
        path = Path(ibtracs_dir) / f"IBTrACS.{basin}.v04r01.nc"
        with xr.open_dataset(path, decode_times=False) as ds:
            atcf = _text(ds["usa_atcf_id"].values)  # (storm, date_time)
            iso = _text(ds["iso_time"].values)  # (storm, date_time)
            status = _text(ds["usa_status"].values)  # (storm, date_time)
        storm = _per_record(atcf, iso.shape)
        ok = (iso != "") & (storm != "")
        parts.append(
            pd.DataFrame(
                {
                    "storm_id": storm[ok],
                    "time": pd.to_datetime(iso[ok]),
                    "usa_status": status[ok],
                }
            )
        )
    out = pd.concat(parts, ignore_index=True)
    return out.drop_duplicates(["storm_id", "time"])
