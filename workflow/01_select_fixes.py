"""Step 01: flag every ROCLOUD fix and select the storm sample of the article.

    python workflow/01_select_fixes.py

Reads   config/analysis.yaml, config/paths.yaml (rocloud_dat_dir: the published
        NA_ and EP_TCSize_1998_2025.dat of ROCLOUD 3.0.0; or rocloud_fixes, the
        csv of the production, for development; ibtracs_dir, land_shapefile)
Writes  data/processed/fixes.csv           every fix with its flags (nothing dropped)
        data/processed/sample_summary.csv  storms and fixes by basin and category
        data/processed/01_select_fixes.log the counts printed below
"""

from __future__ import annotations

import sys
from pathlib import Path

from rocloud_rain.config import ROOT, load_config
from rocloud_rain.geometry import load_land
from rocloud_rain.io import DAT_FILES, read_dat, read_fixes, read_ibtracs_status, sha256
from rocloud_rain.selection import flag_fixes, sample_summary, storms_only_through_w


def main() -> None:
    cfg = load_config()
    paths = cfg["paths"]
    if not paths:
        sys.exit(
            "config/paths.yaml is missing: copy config/paths.example.yaml and edit it"
        )
    out_dir = ROOT / paths.get("data_dir", "data") / "processed"
    out_dir.mkdir(parents=True, exist_ok=True)

    # inputs: the published .dat files (reproducible from the download) or the csv
    if paths.get("rocloud_dat_dir"):
        dat_dir = Path(paths["rocloud_dat_dir"])
        fixes = read_dat(dat_dir)
        inputs = [dat_dir / f for f in DAT_FILES.values()]
    else:
        fixes = read_fixes(paths["rocloud_fixes"])
        inputs = [Path(paths["rocloud_fixes"])]
    status = read_ibtracs_status(paths["ibtracs_dir"])
    land = load_land(cfg)
    df = flag_fixes(fixes, cfg, status, land)

    log = []

    def say(msg: str = "") -> None:
        print(msg)
        log.append(msg)

    land_cfg = cfg["land"]
    for f in inputs:
        say(f"input {f.name}: sha256 {sha256(f)}")
    say(f"land: {len(land.names)} countries: {', '.join(land.names)}")
    say(f"  excluded countries: {', '.join(land_cfg.get('exclude_admin', []))}")
    say(
        f"  islands of continental countries farther than "
        f"{land_cfg['max_island_distance_km']} km, dropped: {len(land.dropped)}"
    )
    for d in sorted(land.dropped, key=lambda d: (d["admin"], d["lon"])):
        say(
            f"    {d['admin']}: {d['lat']:.2f}N {d['lon']:.2f}E "
            f"({d['distance_km']} km)"
        )
    say(f"  footprint: {land_cfg.get('footprint', 'quadrants')}")
    say(f"fixes {len(df)}, storms {df['storm_id'].nunique()}")
    say(
        f"  synoptic {df['synoptic'].sum()}, in period {df['in_period'].sum()}, "
        f"with radii {df['has_radii'].sum()}"
    )
    unmatched = df["usa_status"].isna() & df["synoptic"]
    say(f"  synoptic fixes without IBTrACS status (kept) {unmatched.sum()}")
    excluded = (~df["status_ok"]) & df["synoptic"]
    say(
        f"  synoptic fixes excluded by status {excluded.sum()}: "
        f"{df.loc[excluded, 'usa_status'].value_counts().to_dict()}"
    )
    say(f"  usable {df['usable'].sum()}, touching land {df['touches_land'].sum()}")
    for col in ("touches_land_quadrants", "touches_land_circle"):
        n_storms = df.loc[df[col], "storm_id"].nunique()
        say(f"    {col}: fixes {df[col].sum()}, storms {n_storms}")
    by_q = {q: int(df[f"land_{q}"].sum()) for q in ("ne", "nw", "sw", "se")}
    say(f"    fixes with land in each quadrant: {by_q}")
    sample = df[df["in_sample"]]
    say(
        f"sample: storms {sample['storm_id'].nunique()}, fixes {len(sample)}, "
        f"of them CCCC {sample['all_cloud'].sum()}"
    )
    only_w = storms_only_through_w(df)
    say(f"storms that touch land only through fixes with a W quadrant: {len(only_w)}")
    if only_w:
        say("  " + ", ".join(only_w))

    df.to_csv(out_dir / "fixes.csv", index=False)
    summary = sample_summary(df)
    summary.to_csv(out_dir / "sample_summary.csv", index=False)
    say()
    say(summary.to_string(index=False))
    (out_dir / "01_select_fixes.log").write_text(
        "\n".join(log) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
