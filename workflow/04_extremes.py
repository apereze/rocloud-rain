"""Step 04: extreme 6-h rain inside the ROCLOUD footprint of every fix.

    python workflow/04_extremes.py

Reads   data/processed/fixes.csv (step 01), data/processed/mswep_6h_p95.nc
        (step 03), data/interim/land_mask_mswep.npz (step 02), MSWEP 6 h files
Writes  data/interim/extremes_rings.npz  number of extreme cells per fix,
            quadrant and 50-km ring: ext_{all,land}_{main,sens}; keys storm_id,
            time; found
        data/interim/extremes_grid.npz   number of extreme events of the TCs
            in every MSWEP cell, 1998-2025, both thresholds (P95 map)
        data/interim/04_extremes.log

An extreme cell of a fix: a MSWEP cell inside the footprint (same geometry as
step 02: quadrant radii, 50-km rings) whose accumulation ending at the time of
the fix is above the P95 of its wet windows (main: wet >= 0.25 mm; sens: wet
>= 1 mm). Each extreme cell is one extreme event, as in the draft. All
quadrants are stored; figures choose them with quadrants.main (D016).
"""

from __future__ import annotations

import importlib.util
import time
from pathlib import Path

import numpy as np

from rocloud_rain.config import ROOT, load_config
from rocloud_rain.extremes import fix_extremes
from rocloud_rain.geometry import QUADRANTS
from rocloud_rain.io import read_flagged_fixes
from rocloud_rain.rain import RingGrid
from rocloud_rain.selection import quadrant_use

RADIUS_COLUMNS = [f"r_{q}" for q in QUADRANTS]
NAMES = ("ext_all_main", "ext_land_main", "ext_all_sens", "ext_land_sens")

# the MSWEP reader of step 02 (one file per season, whole season in memory)
_spec = importlib.util.spec_from_file_location(
    "step02", Path(__file__).with_name("02_rain_per_fix.py")
)
_step02 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_step02)


def main() -> None:
    import xarray as xr

    cfg = load_config()
    paths, rc = cfg["paths"], cfg["rainfall"]
    data_dir = ROOT / paths.get("data_dir", "data")
    mswep = Path(paths["mswep_6h_dir"])

    with xr.open_dataset(data_dir / "processed" / "mswep_6h_p95.nc") as ds:
        p95 = ds["p95_wet"].values  # (wet, lat, lon): main, sensitivity
        p_lat, p_lon = ds["lat"].values, ds["lon"].values
    land_file = np.load(data_dir / "interim" / "land_mask_mswep.npz")
    land = land_file["land"]

    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    fixes = fixes[fixes["in_sample"]].reset_index(drop=True)
    width = float(rc["ring_width_km"])
    n_rings = int(np.ceil(rc["max_radius_km"] / width))
    out = {k: np.zeros((len(fixes), 4, n_rings), np.int32) for k in NAMES}
    found = np.zeros(len(fixes), bool)
    use_q = quadrant_use(fixes, cfg["quadrants"]["main"])
    grid_count = np.zeros((2, p_lat.size, p_lon.size), np.int32)
    log = []

    def say(msg: str) -> None:
        print(msg, flush=True)
        log.append(msg)

    t0 = time.time()
    for year, group in fixes.groupby(fixes["time"].dt.year):
        path = mswep / f"mswep_v3_6h_{year}.nc"
        if not path.exists():
            say(f"{year}: {path.name} not found")
            continue
        times, lat, lon, data = _step02.load_year(path)
        if not (np.allclose(lat, p_lat) and np.allclose(lon, p_lon)):
            raise ValueError("MSWEP grid differs from the grid of step 03")
        grid = RingGrid(lat, lon, width, n_rings, 0.0, land=land)
        where = {t: k for k, t in enumerate(times)}
        n_ext = 0
        for i, fix in group.iterrows():
            k = where.get(fix["time"])
            if k is None:
                continue
            radii = fix[RADIUS_COLUMNS].to_numpy(float)
            c = grid.fix_cells(data[k], fix["lat"], fix["lon"], radii)
            found[i] = True
            e = fix_extremes(c, p95, n_rings)
            if c is not None:  # count per cell for the P95 map
                use = c["inside"] & use_q[i][c["q"]]
                thr = p95[:, c["rows"], c["cols"]]
                for w in range(2):
                    grid_count[w, c["rows"], c["cols"]] += use & (c["p"] > thr[w])
            for w, tag in enumerate(("main", "sens")):
                out[f"ext_all_{tag}"][i] = e["all"][w]
                out[f"ext_land_{tag}"][i] = e["land"][w]
            n_ext += int(out["ext_all_main"][i].sum())
        say(
            f"{year}: {int(found[group.index].sum())}/{len(group)} fixes, "
            f"{n_ext} extreme cells (main) ({time.time() - t0:.0f} s)"
        )
        del data

    for k in NAMES:
        say(f"{k}: {int(out[k].sum())} extreme cells")
    np.savez_compressed(
        data_dir / "interim" / "extremes_rings.npz",
        storm_id=fixes["storm_id"].to_numpy(str),
        time=fixes["time"].dt.strftime("%Y-%m-%d %H:%M").to_numpy(str),
        found=found,
        ring_width_km=width,
        **out,
    )
    np.savez_compressed(
        data_dir / "interim" / "extremes_grid.npz",
        lat=p_lat,
        lon=p_lon,
        count_main=grid_count[0],
        count_sens=grid_count[1],
    )
    (data_dir / "interim" / "04_extremes.log").write_text(
        "\n".join(log) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
