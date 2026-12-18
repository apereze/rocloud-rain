"""Readers: ROCLOUD 3.0.0 fixes (published .dat files) and IBTrACS v04r01 status."""

from __future__ import annotations

import hashlib
import re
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


# Fixed-width fix lines of NA_TCSize_1998_2025.dat and EP_TCSize_1998_2025.dat
# (docs/database_README_v3.txt of ROCLOUD 3.0.0): (name, first char, last char),
# 1-based and inclusive as in the README.
DAT_FIELDS = [
    ("date", 1, 8),
    ("hhmm", 11, 14),
    ("lat", 15, 21),
    ("lon", 22, 28),
    ("vmax_kt", 29, 32),
    ("pmin_hpa", 33, 38),
    ("r_ne", 39, 48),
    ("r_nw", 49, 58),
    ("r_sw", 59, 68),
    ("r_se", 69, 78),
    ("r_mean", 79, 88),
    ("asymmetry", 89, 94),
    ("dispersion", 95, 100),
    ("solidity", 101, 106),
    ("rpb_ne", 107, 116),
    ("rpb_nw", 117, 126),
    ("rpb_sw", 127, 136),
    ("rpb_se", 137, 146),
    ("rpb_mean", 147, 156),
    ("n_quadrants", 157, 162),
    ("radius_source", 163, 168),
]
DAT_FILES = {"NA": "NA_TCSize_1998_2025.dat", "EP": "EP_TCSize_1998_2025.dat"}
MISSING = -9999.0


# one token per field: numbers (also when a -9999.00 overflows its column and
# touches the next one) and the four letters of radius_source (C, W or -)
_TOKEN = re.compile(r"[-+]?\d+(?:\.\d+)?|[CW-]{4}")


def _parse_dat(path: Path) -> pd.DataFrame:
    """Header lines (ATCF id, name, number of fixes) and one line per fix.

    The fix lines are fixed width (168 characters), but they are read by
    tokens, so that a missing value written wider than its column (-9999.00 in
    a 6-character column) cannot shift the fields that follow.
    """
    names = [k for k, _, _ in DAT_FIELDS]
    rows = []
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        storm_id, name, n = (x.strip() for x in lines[i].split(",")[:3])
        for j, line in enumerate(lines[i + 1 : i + 1 + int(n)], start=i + 2):
            tokens = _TOKEN.findall(line)
            if len(tokens) != len(names):
                raise ValueError(
                    f"{Path(path).name}, line {j}: {len(tokens)} fields, "
                    f"{len(names)} expected: {line!r}"
                )
            rec = dict(zip(names, tokens, strict=True))
            rec["storm_id"], rec["storm_name"] = storm_id, name
            rows.append(rec)
        i += 1 + int(n)
    return pd.DataFrame(rows)


def read_dat(dat_dir: str | Path) -> pd.DataFrame:
    """ROCLOUD 3.0.0 fixes from the published files NA_ and EP_TCSize_1998_2025.dat.

    Same columns as read_fixes uses downstream: storm_id, storm_name, time, lat,
    lon, vmax_kt, vmax_ms, pmin_hpa, r_ne, r_nw, r_sw, r_se, r_mean, asymmetry,
    dispersion, solidity, rpb_*, n_quadrants, radius_source, basin, has_radii.
    -9999 becomes NaN; a "-" in radius_source marks a quadrant without radius.
    """
    parts = [_parse_dat(Path(dat_dir) / f) for f in DAT_FILES.values()]
    df = pd.concat(parts, ignore_index=True)
    df["time"] = pd.to_datetime(df["date"] + df["hhmm"], format="%Y%m%d%H%M")
    numeric = [
        k for k, _, _ in DAT_FIELDS if k not in ("date", "hhmm", "radius_source")
    ]
    for k in numeric:
        df[k] = pd.to_numeric(df[k]).replace(MISSING, np.nan)
    df["vmax_kt"] = df["vmax_kt"].astype("Int64")
    df["vmax_ms"] = df["vmax_kt"].astype(float) * KT_TO_MS
    src = df["radius_source"].where(~df["radius_source"].str.contains("-"), "")
    df["radius_source"] = src.replace("", np.nan)
    df["basin"] = basin_of(df["storm_id"])
    df["has_radii"] = df[QUADRANT_COLUMNS + ["r_mean"]].notna().all(axis=1)
    df = df.drop(columns=["date", "hhmm"])
    return df.sort_values(["storm_id", "time"]).reset_index(drop=True)


def sha256(path: str | Path) -> str:
    """SHA-256 of a file, to tie results to the exact input."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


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
