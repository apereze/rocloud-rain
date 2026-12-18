"""Step 06: pre-storm mixed layer depth anomaly in each region (Fig. 10).

    python workflow/06_mld.py                # pre-storm (environment.pre_storm_hours)
    python workflow/06_mld.py --pre-hours 0  # sensitivity: MLD on the day of the fix

Reads   data/processed/fixes.csv (step 01); GLORYS12V1 daily mixed layer depth
        (paths.glorys_dir / environment.glorys_file, variable mlotst)
Writes  data/interim/mld_R#.npz       composite anomaly map of each region
        data/interim/mld_fixes.csv    pre-storm MLD and its anomaly in the box, per fix
        data/interim/06_mld.log
        (with --pre-hours H other than the configured one: mld_preHh_R#.npz,
        mld_fixes_preHh.csv, 06_mld_preHh.log)

For every fix of environment.fixes in the box of a region, the MLD of the day
environment.pre_storm_hours before the fix (so the deepening by the storm's own
mixing is left out) minus the climatology of that calendar month over
environment.mld_years (1998-2024: the file ends in 2024, D023). Map: box +
environment.map_buffer_deg, clipped to the file (10-30 N, 135-65 W).

One pass through the file, a month at a time (sequential reading of the 19 GB
file): the monthly sums give the climatology and, as the anomaly is linear,
the composite anomaly is sum_m (S_m - n_m clim_m) / sum_m n_m, S_m and n_m being
the sum and count of the pre-storm MLD of the fixes whose day falls in month m.
"""

from __future__ import annotations

import argparse
import time
import warnings

import numpy as np
import pandas as pd

from rocloud_rain.config import ROOT, load_config
from rocloud_rain.environment import map_extent
from rocloud_rain.io import read_flagged_fixes

PER_FIX = ["storm_id", "time", "region", "category", "month", "mld_box"]


def clip_extent(ext, lat, lon):
    x0, x1, y0, y1 = ext
    return (
        max(x0, float(lon.min())),
        min(x1, float(lon.max())),
        max(y0, float(lat.min())),
        min(y1, float(lat.max())),
    )


def region_grids(lat, lon, regions, buffer_deg, n_months) -> dict:
    grids = {}
    for name, box in regions.items():
        ext = clip_extent(map_extent(box, buffer_deg), lat, lon)
        rows = np.flatnonzero((lat >= ext[2]) & (lat <= ext[3]))
        cols = np.flatnonzero((lon >= ext[0]) & (lon <= ext[1]))
        bx0, bx1, by0, by1 = box
        la, lo = lat[rows], lon[cols]
        shape = (n_months, rows.size, cols.size)
        grids[name] = {
            "rows": slice(rows[0], rows[-1] + 1),
            "cols": slice(cols[0], cols[-1] + 1),
            "lat": la,
            "lon": lo,
            "in_box": np.outer((la >= by0) & (la <= by1), (lo >= bx0) & (lo <= bx1)),
            "clim_sum": np.zeros(shape),
            "clim_n": np.zeros(shape, np.int32),
            "fix_sum": np.zeros(shape),
            "fix_n": np.zeros(shape, np.int32),
        }
    return grids


def composite(blocks, grids, sel, months, say=print) -> list[dict]:
    """Accumulate climatology and pre-storm sums in one pass.

    blocks yields (year, month, days of the block, block[time, lat, lon]);
    sel has region, day (pre-storm day), storm_id, time, category.
    """
    t0 = time.time()
    per_fix, last_year = [], None
    for year, m, bdays, block in blocks:
        im = months.index(m)
        this = sel[(sel["day"].dt.year == year) & (sel["day"].dt.month == m)]
        for name, g in grids.items():
            sub = block[:, g["rows"], g["cols"]]
            ok = np.isfinite(sub)
            g["clim_sum"][im] += np.where(ok, sub, 0).sum(axis=0)
            g["clim_n"][im] += ok.sum(axis=0)
            for f in this[this["region"] == name].itertuples(index=False):
                k = bdays.get_indexer([f.day])[0]
                if k < 0:
                    continue
                field = sub[k]
                okf = np.isfinite(field)
                g["fix_sum"][im] += np.where(okf, field, 0)
                g["fix_n"][im] += okf
                box = field[g["in_box"]]
                per_fix.append(
                    dict(
                        zip(
                            PER_FIX,
                            [f.storm_id, f.time, name, f.category, m, np.nanmean(box)],
                            strict=True,
                        )
                    )
                )
        if year != last_year:
            say(f"  {year} ({time.time() - t0:.0f} s)")
            last_year = year
    return per_fix


def finish(grids, per_fix: list[dict], months) -> tuple[dict, pd.DataFrame]:
    """Anomaly maps and the anomaly in the box of each fix."""
    out = {}
    pf = pd.DataFrame(per_fix, columns=PER_FIX)
    pf["mld_anom_box"] = np.nan
    for name, g in grids.items():
        with np.errstate(invalid="ignore", divide="ignore"):
            clim = g["clim_sum"] / g["clim_n"]
            n = g["fix_n"].sum(axis=0)
            excess = g["fix_sum"] - g["fix_n"] * np.nan_to_num(clim)
            anom = excess.sum(axis=0) / n
            with warnings.catch_warnings():  # land: no value in any month
                warnings.simplefilter("ignore", RuntimeWarning)
                clim_mean = np.nanmean(clim, axis=0)
        anom[n == 0] = np.nan
        clim_box = {
            m: np.nanmean(clim[i][g["in_box"]]) if g["in_box"].any() else np.nan
            for i, m in enumerate(months)
        }
        mask = pf["region"] == name
        pf.loc[mask, "mld_anom_box"] = pf.loc[mask, "mld_box"] - pf.loc[
            mask, "month"
        ].map(clim_box)
        out[name] = {
            "lat": g["lat"],
            "lon": g["lon"],
            "anom": anom,
            "n": n,
            "clim_mean": clim_mean,
        }
    return out, pf


def suffix_for(hours: float, cfg: dict) -> str:
    """'' for the configured pre-storm lag, '_preHh' for a sensitivity run."""
    default = float(cfg["environment"]["pre_storm_hours"])
    return "" if hours == default else f"_pre{hours:g}h"


def main(argv: list[str] | None = None) -> None:
    import xarray as xr

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pre-hours", type=float, default=None)
    args = ap.parse_args(argv)
    cfg = load_config()
    env, regions = cfg["environment"], cfg["regions"]
    hours = float(env["pre_storm_hours"]) if args.pre_hours is None else args.pre_hours
    suffix = suffix_for(hours, cfg)
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    out_dir = data_dir / "interim"
    out_dir.mkdir(parents=True, exist_ok=True)
    log = []

    def say(msg: str = "") -> None:
        print(msg, flush=True)
        log.append(msg)

    t0 = time.time()
    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    fixes = fixes[fixes[env["fixes"]]].copy()
    fixes["region"] = ""
    for name, (x0, x1, y0, y1) in regions.items():
        inside = fixes["lon"].between(x0, x1) & fixes["lat"].between(y0, y1)
        fixes.loc[inside, "region"] = name
    sel = fixes[fixes["region"] != ""].copy()
    pre = pd.Timedelta(hours=hours)
    say(f"MLD {hours:g} h before the fix")
    sel["day"] = (sel["time"] - pre).dt.floor("D")
    y0, y1 = env["mld_years"]
    in_file = sel["day"].dt.year.between(y0, y1)
    say(
        f"fixes in the regions: {len(sel)}; pre-storm day in {y0}-{y1}: "
        f"{in_file.sum()} ({(~in_file).sum()} later, outside the file)"
    )
    sel = sel[in_file]
    months = sorted(set(sel["day"].dt.month))

    path = ROOT / cfg["paths"]["glorys_dir"] / env["glorys_file"]
    ds = xr.open_dataset(path)
    ren = {"latitude": "lat", "longitude": "lon"}
    ds = ds.rename({k: v for k, v in ren.items() if k in ds.variables})
    da = ds["mlotst"]
    if "depth" in da.dims:
        da = da.isel(depth=0)
    da = da.transpose("time", "lat", "lon")
    lat, lon = da["lat"].values, da["lon"].values
    days = pd.DatetimeIndex(da["time"].values).floor("D")
    say(
        f"GLORYS {path.name}: {days[0]:%Y-%m-%d} to {days[-1]:%Y-%m-%d}, "
        f"grid {lat.size} x {lon.size}, months {months}"
    )

    def blocks():
        for year in range(y0, y1 + 1):
            for m in months:
                idx = np.flatnonzero((days.year == year) & (days.month == m))
                if idx.size:  # whole month, sequential reading
                    block = da.isel(time=slice(idx[0], idx[-1] + 1)).values
                    yield year, m, days[idx[0] : idx[-1] + 1], block

    grids = region_grids(lat, lon, regions, float(env["map_buffer_deg"]), len(months))
    per_fix = composite(blocks(), grids, sel, months, say)
    ds.close()
    maps, pf = finish(grids, per_fix, months)
    for name, res in maps.items():
        np.savez_compressed(
            out_dir / f"mld{suffix}_{name}.npz", box=np.array(regions[name]), **res
        )
        nf = int((pf["region"] == name).sum())
        say(f"  {name}: {nf} fixes; map from up to {int(res['n'].max())} fixes")
    pf.to_csv(out_dir / f"mld_fixes{suffix}.csv", index=False)
    say(f"done in {time.time() - t0:.0f} s")
    (out_dir / f"06_mld{suffix}.log").write_text("\n".join(log) + "\n", "utf-8")


if __name__ == "__main__":
    main()
