"""Step 02: MSWEP 6 h rain inside the ROCLOUD footprint of every fix of the sample.

    python workflow/02_rain_per_fix.py                 # 1998-2025
    python workflow/02_rain_per_fix.py --years 2005 2005   # quick test

Reads   data/processed/fixes.csv (step 01), MSWEP 6 h mswep_v3_6h_YYYY.nc
        (precipitation in mm over (T-6 h, T], lat ascending)
Writes  data/interim/rain_rings.npz   per fix, quadrant and ring of 50 km:
            area, rain (mm km2), wet_area, wet_rain, ncell; keys storm_id, time
        data/interim/02_rain_per_fix.log

The fix at T takes the accumulation ending at T (C05). A cell enters when its
distance is within the radius of its own quadrant (rocloud_rain.rain). All
quadrants are stored; which ones a figure uses (cloud only, D007) is decided
by the figure script. Rings: k * ring_width_km <= r < (k + 1) * ring_width_km,
up to max_radius_km.
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from rocloud_rain.config import ROOT, load_config
from rocloud_rain.geometry import QUADRANTS
from rocloud_rain.io import read_flagged_fixes
from rocloud_rain.rain import FIELDS, RingGrid

RADIUS_COLUMNS = [f"r_{q}" for q in QUADRANTS]


def load_year(path: Path):
    """Whole season of one year in memory (the files are chunked along time)."""
    import xarray as xr

    with xr.open_dataset(path) as ds:
        da = ds["precipitation"]
        if list(da.dims) != ["time", "lat", "lon"]:
            da = da.transpose("time", "lat", "lon")
        lat, lon = da["lat"].values, da["lon"].values
        times = pd.DatetimeIndex(da["time"].values).round("h")
        data = da.values.astype("float32")
    if lat[0] > lat[-1]:
        lat, data = lat[::-1], data[:, ::-1, :]
    return times, lat, lon, data


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--years", type=int, nargs=2, metavar=("Y0", "Y1"))
    args = ap.parse_args()

    cfg = load_config()
    paths, rain_cfg = cfg["paths"], cfg["rainfall"]
    data_dir = ROOT / paths.get("data_dir", "data")
    out_dir = data_dir / "interim"
    out_dir.mkdir(parents=True, exist_ok=True)
    mswep = Path(paths["mswep_6h_dir"])

    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    fixes = fixes[fixes["in_sample"]].reset_index(drop=True)
    if args.years:
        fixes = fixes[fixes["time"].dt.year.between(*args.years)].reset_index(drop=True)
    width = float(rain_cfg["ring_width_km"])
    n_rings = int(np.ceil(rain_cfg["max_radius_km"] / width))
    wet_mm = float(cfg["extremes"]["wet_threshold_mm"])

    shape = (len(fixes), 4, n_rings)
    sums = {k: np.zeros(shape, np.float32) for k in FIELDS}
    found = np.zeros(len(fixes), bool)
    log = []

    def say(msg: str) -> None:
        print(msg, flush=True)
        log.append(msg)

    t0 = time.time()
    for year, group in fixes.groupby(fixes["time"].dt.year):
        path = mswep / f"mswep_v3_6h_{year}.nc"
        if not path.exists():
            say(f"{year}: {path.name} not found, {len(group)} fixes without rain")
            continue
        t1 = time.time()
        times, lat, lon, data = load_year(path)
        grid = RingGrid(lat, lon, width, n_rings, wet_mm)
        where = pd.Series(np.arange(len(times)), index=times)
        n_ok = 0
        for i, fix in group.iterrows():
            k = where.get(fix["time"])
            if k is None or not np.isfinite(data[k]).any():
                continue
            s = grid.fix_rings(
                data[k], fix["lat"], fix["lon"], fix[RADIUS_COLUMNS].to_numpy(float)
            )
            for name in FIELDS:
                sums[name][i] = s[name]
            found[i] = True
            n_ok += 1
        say(
            f"{year}: {n_ok}/{len(group)} fixes with a 6-h window "
            f"({time.time() - t1:.0f} s)"
        )
        del data

    missing = fixes.loc[~found, ["storm_id", "time"]]
    say(
        f"total: {found.sum()}/{len(fixes)} fixes with rain; "
        f"{len(missing)} without a window (e.g. 1 May 00 UTC, outside the files); "
        f"{time.time() - t0:.0f} s"
    )
    np.savez_compressed(
        out_dir / "rain_rings.npz",
        storm_id=fixes["storm_id"].to_numpy(str),
        time=fixes["time"].dt.strftime("%Y-%m-%d %H:%M").to_numpy(str),
        found=found,
        ring_width_km=width,
        **sums,
    )
    (out_dir / "02_rain_per_fix.log").write_text("\n".join(log) + "\n", "utf-8")


if __name__ == "__main__":
    main()
