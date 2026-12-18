"""Regions R1-R4 of Figs. 7-10: coastal boxes where land-impacting TCs spend most time.

    python scripts/regiones_impacto.py

Reads   data/processed/fixes.csv (step 01), data/interim/land_mask_mswep.npz
        (step 02: land of Mexico, Central America and the Caribbean on the
        MSWEP grid), config/analysis.yaml (region_rule)
Writes  build/diag/regiones_candidatas.csv  every candidate box with its score
Prints  the boxes chosen, ready to copy to regions: in config/analysis.yaml.

Rule (D028): boxes of box_deg x box_deg moved by step_deg over the domain;
a box is coastal when land_fraction[0] <= share of land cells <= land_fraction[1]
(it touches the coast but the composites of SST and MLD keep ocean); score =
number of usable 6-h fixes whose footprint touches land (touches_land) with the
centre in the box, i.e. time spent by land-impacting storms next to the coast,
which is what accumulates rain; the number of storms is reported too. The
per_basin best boxes of each basin (basin = most frequent among its fixes),
without overlap.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from rocloud_rain.config import ROOT, load_config, out_dirs
from rocloud_rain.io import read_flagged_fixes


def candidates(fixes, lat, lon, land, rule, domain) -> pd.DataFrame:
    size, step = float(rule["box_deg"]), float(rule["step_deg"])
    lo, hi = rule["land_fraction"]
    rows = []
    for x0 in np.arange(domain["lon"][0], domain["lon"][1] - size + 1e-9, step):
        in_x = fixes["lon"].between(x0, x0 + size)
        cols = (lon >= x0) & (lon <= x0 + size)
        for y0 in np.arange(domain["lat"][0], domain["lat"][1] - size + 1e-9, step):
            m = in_x & fixes["lat"].between(y0, y0 + size)
            if not m.any():
                continue
            frac = float(land[np.ix_((lat >= y0) & (lat <= y0 + size), cols)].mean())
            sub = fixes[m]
            rows.append(
                {
                    "lon_min": x0,
                    "lon_max": x0 + size,
                    "lat_min": y0,
                    "lat_max": y0 + size,
                    "fixes": int(m.sum()),
                    "storms": sub["storm_id"].nunique(),
                    "basin": sub["basin"].mode().iat[0],
                    "land_fraction": round(frac, 3),
                    "coastal": lo <= frac <= hi,
                }
            )
    return pd.DataFrame(rows)


def choose(cand: pd.DataFrame, rule) -> pd.DataFrame:
    key = rule["rank_by"]
    other = "storms" if key == "fixes" else "fixes"
    c = cand[cand["coastal"]].sort_values([key, other], ascending=False)
    chosen = []
    for basin in rule["basins"]:
        n = 0
        for r in c[c["basin"] == basin].itertuples():
            overlap = any(
                r.lon_min < q.lon_max
                and q.lon_min < r.lon_max
                and r.lat_min < q.lat_max
                and q.lat_min < r.lat_max
                for q in chosen
            )
            if not overlap:
                chosen.append(r)
                n += 1
            if n == int(rule["per_basin"]):
                break
    return pd.DataFrame(chosen).drop(columns="Index")


def main() -> None:
    cfg = load_config()
    rule = cfg["region_rule"]
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    z = np.load(data_dir / "interim" / "land_mask_mswep.npz")
    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    fixes = fixes[fixes["usable"] & fixes["touches_land"]]
    cand = candidates(fixes, z["lat"], z["lon"], z["land"], rule, cfg["domain"])
    out = out_dirs(cfg)["diag"] / "regiones_candidatas.csv"
    cand.to_csv(out, index=False)
    chosen = choose(cand, rule)
    print(
        f"fixes touching land: {len(fixes)} ({fixes['storm_id'].nunique()} storms); "
        f"candidates {len(cand)}, coastal {int(cand['coastal'].sum())} -> {out.name}"
    )
    key = rule["rank_by"]
    for basin in rule["basins"]:
        top = cand[cand["coastal"] & (cand["basin"] == basin)].nlargest(5, key)
        print(f"best coastal boxes {basin} by {key}:")
        print(top.to_string(index=False))
    print("\nregions:")
    for i, r in enumerate(chosen.itertuples(), 1):
        print(
            f"  R{i}: [{r.lon_min:.1f}, {r.lon_max:.1f}, {r.lat_min:.1f}, "
            f"{r.lat_max:.1f}]   # {r.basin}: {r.fixes} fixes, {r.storms} storms, "
            f"land {r.land_fraction:.0%}"
        )
    print("current in config/analysis.yaml:")
    for name, box in cfg["regions"].items():
        print(f"  {name}: {box}")


if __name__ == "__main__":
    main()
