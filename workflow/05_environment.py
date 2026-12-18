"""Step 05: ERA5 environment of the TCs in each region (Figs. 8-9).

    python workflow/05_environment.py              # maps and cross sections
    python workflow/05_environment.py maps         # only SST and shear (1 degree)
    python workflow/05_environment.py sections     # only q and omega

Reads   data/processed/fixes.csv (step 01); ERA5 GRIB of scripts/descargar_era5.py:
        era5_dir/{YYYY}/{MM}/sst.grib, wind.grib (1 degree) and, for the cross
        sections, era5_vert025_dir/R#/{YYYY}/{MM}/vert_full.grib (0.25 degree,
        environment.section_source: era5_vert025) or era5_dir/.../vert.grib
Writes  data/interim/environment_R#.npz    composite maps and cross section
        data/interim/environment_fixes.csv one row per fix: region, annulus
                                           shear, pre-storm SST at the centre
        data/interim/05_environment.log

Fixes: environment.fixes (all usable ROCLOUD fixes) whose centre lies in the
box of a region. Every fix weighs the same.
Maps (box + environment.map_buffer_deg): SST environment.pre_storm_hours
before the fix (the cold wake of the storm itself is left out) and the shear at
the time of the fix: composite shear vector mean(V200 - V850) (shear_u,
shear_v; its magnitude is drawn) and mean magnitude mean|V200 - V850|
(shear_mean, larger: it keeps the storm's own circulation and the variability).
Annulus shear: |mean V200 - mean V850| over 200-800 km of the centre (SHIPS).
Cross section: q and omega along the parallel of the centre, +-500 km, at the
time of the fix; omega in hPa per hour (negative = ascent), q in g/kg.
"""

from __future__ import annotations

import sys
import time

import numpy as np
import pandas as pd

from rocloud_rain.config import ROOT, load_config
from rocloud_rain.environment import (
    MeanField,
    annulus_shear,
    annulus_weights,
    map_extent,
    section_x_km,
    subgrid,
    zonal_section,
)
from rocloud_rain.era5 import MonthCache
from rocloud_rain.io import read_flagged_fixes


def region_fixes(cfg) -> pd.DataFrame:
    env = cfg["environment"]
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    fixes = fixes[fixes[env["fixes"]]].copy()
    fixes["region"] = ""
    for name, (x0, x1, y0, y1) in cfg["regions"].items():
        inside = fixes["lon"].between(x0, x1) & fixes["lat"].between(y0, y1)
        fixes.loc[inside, "region"] = name
    cols = ["storm_id", "time", "lat", "lon", "category", "region"]
    return fixes.loc[fixes["region"] != "", cols].sort_values("time")


def maps(cfg, sel, say) -> tuple[dict, pd.DataFrame]:
    env, regions = cfg["environment"], cfg["regions"]
    era5 = cfg["paths"]["era5_dir"]
    lev_hi, lev_lo = env["shear_levels_hpa"]
    r0, r1 = env["shear_annulus_km"]
    pre = pd.Timedelta(hours=float(env["pre_storm_hours"]))
    sst_c = MonthCache(era5, "sst", ["sst"])
    wind_c = MonthCache(era5, "wind", ["u", "v"])
    acc, rows = {}, []
    for f in sel.itertuples(index=False):
        row = {"storm_id": f.storm_id, "time": f.time, "region": f.region}
        w = wind_c.at(f.time)
        s = sst_c.at(f.time - pre)
        grid = w[0] if w is not None else (s[0] if s is not None else None)
        if grid is None:
            rows.append(row)
            continue
        lat, lon = grid["lat"], grid["lon"]
        if f.region not in acc:
            ext = map_extent(regions[f.region], float(env["map_buffer_deg"]))
            rs, cs = subgrid(lat, lon, ext)
            shape = (rs.stop - rs.start, cs.stop - cs.start)
            acc[f.region] = {
                "rows": rs,
                "cols": cs,
                "lat": lat[rs],
                "lon": lon[cs],
                "sst": MeanField(shape),
                "shear": MeanField(shape),
                "du": MeanField(shape),
                "dv": MeanField(shape),
            }
        a = acc[f.region]
        if s is not None:
            sst = s[0]["sst"][s[1]] - 273.15
            a["sst"].add(sst[a["rows"], a["cols"]])
            near = annulus_weights(s[0]["lat"], s[0]["lon"], f.lat, f.lon, 0, 100)
            if near.sum() > 0 and np.isfinite(sst[near > 0]).any():
                row["sst_pre_center"] = float(np.nanmean(sst[near > 0]))
        if w is not None:
            d, k = w
            ih = int(np.flatnonzero(d["level"] == lev_hi)[0])
            il = int(np.flatnonzero(d["level"] == lev_lo)[0])
            uh, vh = d["u"][k, ih], d["v"][k, ih]
            ul, vl = d["u"][k, il], d["v"][k, il]
            shear = np.hypot(uh - ul, vh - vl)
            a["shear"].add(shear[a["rows"], a["cols"]])
            a["du"].add((uh - ul)[a["rows"], a["cols"]])
            a["dv"].add((vh - vl)[a["rows"], a["cols"]])
            wts = annulus_weights(lat, lon, f.lat, f.lon, r0, r1)
            row["shear_annulus"] = annulus_shear(uh, vh, ul, vl, wts)
        rows.append(row)
    for name, c in (("sst", sst_c), ("wind", wind_c)):
        if c.missing:
            say(
                f"  {name}: {len(c.missing)} missing files, e.g. {sorted(c.missing)[0]}"
            )
    cols = ["storm_id", "time", "region", "sst_pre_center", "shear_annulus"]
    return acc, pd.DataFrame(rows, columns=cols)


def sections(cfg, sel, say) -> dict:
    env = cfg["environment"]
    x_km = section_x_km(
        float(env["section_half_width_km"]), float(env["section_step_km"])
    )
    out = {}
    for name, g in sel.groupby("region"):
        if env["section_source"] == "era5_vert025":
            root = (
                ROOT / "data/external/era5_vert025"
                if "era5_vert025_dir" not in cfg["paths"]
                else cfg["paths"]["era5_vert025_dir"]
            )
            cache = MonthCache(f"{root}/{name}", "vert_full", ["q", "w"])
        else:
            cache = MonthCache(cfg["paths"]["era5_dir"], "vert", ["q", "w"])
        q = w = None
        levels = None
        for f in g.itertuples(index=False):
            hit = cache.at(f.time)
            if hit is None:
                continue
            d, k = hit
            if levels is None:
                order = np.argsort(d["level"])[::-1]  # 1000 hPa first
                levels = d["level"][order]
                q = MeanField((levels.size, x_km.size))
                w = MeanField((levels.size, x_km.size))
            qs = zonal_section(d["q"][k][order], d["lat"], d["lon"], f.lat, f.lon, x_km)
            ws = zonal_section(d["w"][k][order], d["lat"], d["lon"], f.lat, f.lon, x_km)
            q.add(1000.0 * qs)  # kg/kg -> g/kg
            w.add(36.0 * ws)  # Pa/s -> hPa/h
        if cache.missing:
            say(f"  {name} sections: {len(cache.missing)} missing month files")
        if levels is None:
            say(f"  {name}: no cross section (no {cache.group} files)")
            continue
        out[name] = {
            "sec_x": x_km,
            "sec_levels": levels,
            "q_mean": q.mean(),
            "w_mean": w.mean(),
            "sec_n": q.n.max(),
        }
        say(f"  {name}: cross section from {int(q.n.max())} of {len(g)} fixes")
    return out


def main(argv: list[str]) -> None:
    parts = argv or ["maps", "sections"]
    cfg = load_config()
    out_dir = ROOT / cfg["paths"].get("data_dir", "data") / "interim"
    out_dir.mkdir(parents=True, exist_ok=True)
    log = []

    def say(msg: str = "") -> None:
        print(msg, flush=True)
        log.append(msg)

    t0 = time.time()
    sel = region_fixes(cfg)
    say(f"fixes in the regions ({cfg['environment']['fixes']}): {len(sel)}")
    for name, g in sel.groupby("region"):
        say(f"  {name}: {len(g)} fixes, {g['storm_id'].nunique()} storms")
    results: dict[str, dict] = {name: {} for name in cfg["regions"]}
    for name in cfg["regions"]:  # keep what an earlier run of the other part wrote
        path = out_dir / f"environment_{name}.npz"
        if path.exists():
            results[name] = dict(np.load(path))
    if "maps" in parts:
        acc, per_fix = maps(cfg, sel, say)
        for name, a in acc.items():
            results[name].update(
                map_lat=a["lat"],
                map_lon=a["lon"],
                sst_mean=a["sst"].mean(),
                sst_n=a["sst"].n,
                shear_mean=a["shear"].mean(),
                shear_n=a["shear"].n,
                shear_u=a["du"].mean(),
                shear_v=a["dv"].mean(),
            )
            say(
                f"  {name}: SST from {int(a['sst'].n.max())} fixes, shear from "
                f"{int(a['shear'].n.max())} fixes"
            )
        cats = sel.set_index(["storm_id", "time"])["category"]
        per_fix = per_fix.join(cats, on=["storm_id", "time"])
        per_fix.to_csv(out_dir / "environment_fixes.csv", index=False)
        say(
            f"  pre-storm SST missing for {per_fix['sst_pre_center'].isna().sum()} "
            f"fixes (first days of May need April, not downloaded, or land)"
        )
    if "sections" in parts:
        for name, sec in sections(cfg, sel, say).items():
            results[name].update(sec)
    for name, res in results.items():
        if res:
            np.savez_compressed(out_dir / f"environment_{name}.npz", **res)
    say(f"done in {time.time() - t0:.0f} s")
    (out_dir / "05_environment.log").write_text("\n".join(log) + "\n", "utf-8")


if __name__ == "__main__":
    main(sys.argv[1:])
