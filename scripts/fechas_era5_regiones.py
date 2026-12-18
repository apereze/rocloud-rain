"""Dates and areas of the 0.25-degree download of q and omega for Figs. 8-9.

    python scripts/fechas_era5_regiones.py

Reads   data/processed/fixes.csv (step 01), config/analysis.yaml (regions,
        environment)
Writes  data/interim/era5_dates_R#.txt   one date (YYYY-MM-DD) per line: days with
                                          a fix of environment.fixes in the box
Prints  the command of scripts/descargar_era5.py for each region.

The cross sections are zonal, through the centre, +-500 km: the area is the box
of the region widened by environment.section_lon_margin_deg in longitude (500 km
are 5 degrees at 25 N) and by 0.5 degrees in latitude. Only the vert_full group
(specific humidity and omega at 12 levels, 1000-100 hPa as the draft), at
00/06/12/18 UTC.
"""

from __future__ import annotations

from rocloud_rain.config import ROOT, load_config
from rocloud_rain.io import read_flagged_fixes


def main() -> None:
    cfg = load_config()
    env, regions = cfg["environment"], cfg["regions"]
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    out = data_dir / "interim"
    out.mkdir(parents=True, exist_ok=True)
    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    fixes = fixes[fixes[env["fixes"]]]
    m = float(env["section_lon_margin_deg"])
    root = cfg["paths"].get(
        "era5_vert025_dir", str(ROOT / "data/external/era5_vert025")
    )
    total = 0
    for name, (x0, x1, y0, y1) in regions.items():
        inside = fixes[fixes["lon"].between(x0, x1) & fixes["lat"].between(y0, y1)]
        dates = sorted(set(inside["time"].dt.strftime("%Y-%m-%d")))
        months = {d[:7] for d in dates}
        total += len(months)
        path = out / f"era5_dates_{name}.txt"
        path.write_text("\n".join(dates) + "\n", encoding="utf-8")
        area = f"{y1 + 0.5:g} {x0 - m:g} {y0 - 0.5:g} {x1 + m:g}"
        print(
            f"{name}: {len(inside)} fixes, {inside['storm_id'].nunique()} storms, "
            f"{len(dates)} days in {len(months)} months -> {path.name}"
        )
        print(
            f"  python scripts/descargar_era5.py --root {root}/{name} "
            f"--dates {path} --groups vert_full --hours 0 6 12 18 --grid 0.25 0.25 "
            f"--area {area} --validate"
        )
    print(f"requests in all: {total} (one per region and month)")


if __name__ == "__main__":
    main()
