"""Flags of every fix and the storm sample of the article (workflow step 01)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from rocloud_rain.config import categorize
from rocloud_rain.geometry import QUADRANTS, LandMask

RADIUS_COLUMNS = [f"r_{q}" for q in QUADRANTS]


def flag_fixes(
    fixes: pd.DataFrame, cfg: dict, status: pd.DataFrame | None, land: LandMask
) -> pd.DataFrame:
    """Add one boolean column per criterion; nothing is dropped.

    synoptic     00/06/12/18 UTC and minute 0 (C50)
    in_period    year and month of the analysis
    status_ok    IBTrACS usa_status not in the excluded list (C04); True if unmatched
    usable       synoptic & in_period & status_ok & has_radii
    touches_land footprint reaches the land mask (C59): with land.footprint
                 "quadrants" the four sectors of radii r_ne..r_se, with "circle"
                 the circle of radius Rp
    touches_land_circle  circle of radius Rp reaches land (kept for comparison)
    touches_land_cloud   centre on land or a cloud quadrant (letter C) reaches land
    all_cloud    the four quadrant radii come from clouds (radius_source CCCC, C52)
    in_sample    usable fix of a storm with at least one usable fix touching land
    """
    df = fixes.copy()
    t = df["time"]
    per = cfg["period"]
    df["category"] = categorize(df["vmax_kt"].astype(float), cfg["categories_kt"])
    df["synoptic"] = t.dt.hour.isin(cfg["tracks"]["synoptic_hours"]) & (
        t.dt.minute == 0
    )
    df["in_period"] = t.dt.year.between(
        per["start_year"], per["end_year"]
    ) & t.dt.month.isin(per["months"])

    if status is not None:
        df = df.merge(status, on=["storm_id", "time"], how="left")
        df["status_ok"] = ~df["usa_status"].isin(cfg["tracks"]["exclude_status"])
    else:
        df["usa_status"] = pd.NA
        df["status_ok"] = True

    df["usable"] = df["synoptic"] & df["in_period"] & df["status_ok"] & df["has_radii"]
    use = df["usable"].to_numpy()
    rp = df[cfg["tracks"]["size_radius"]]
    df["touches_land_circle"] = land.circle_touches(df["lat"], df["lon"], rp) & use

    centre = np.zeros(len(df), bool)
    touch = np.zeros((len(df), 4), bool)
    centre[use], touch[use] = land.quadrants_touch(
        df.loc[use, "lat"], df.loc[use, "lon"], df.loc[use, RADIUS_COLUMNS]
    )
    source = df["radius_source"].fillna("WWWW").str.pad(4, fillchar="W")
    cloud = np.column_stack([source.str[i].eq("C") for i in range(4)])
    df["touches_land_quadrants"] = centre | touch.any(axis=1)
    df["touches_land_cloud"] = centre | (touch & cloud).any(axis=1)
    for i, q in enumerate(QUADRANTS):
        df[f"land_{q}"] = touch[:, i]

    footprint = cfg["land"].get("footprint", "quadrants")
    if footprint == "quadrants":
        df["touches_land"] = df["touches_land_quadrants"]
    elif footprint == "circle":
        df["touches_land"] = df["touches_land_circle"]
    else:
        raise ValueError(f"land.footprint must be quadrants or circle: {footprint}")
    df["all_cloud"] = df["radius_source"].eq("CCCC")

    storms = df.loc[df["touches_land"], "storm_id"].unique()
    df["in_sample"] = df["usable"] & df["storm_id"].isin(storms)
    return df


def storms_only_through_w(df: pd.DataFrame) -> list[str]:
    """Storms that reach land only through quadrants without cloud (letter W).

    None of their land-touching fixes has the centre on land or a cloud quadrant
    reaching land, so they enter the sample only because W quadrants took r_out.
    """
    touch = df[df["touches_land"]]
    by_storm = touch["touches_land_cloud"].groupby(touch["storm_id"]).any()
    return sorted(by_storm[~by_storm].index)


def sample_summary(df: pd.DataFrame) -> pd.DataFrame:
    """Storms and fixes of the sample by basin and category, with totals."""
    s = df[df["in_sample"]]
    table = (
        s.groupby(["basin", "category"])
        .agg(
            storms=("storm_id", "nunique"),
            fixes=("storm_id", "size"),
            fixes_all_cloud=("all_cloud", "sum"),
        )
        .reset_index()
    )
    totals = (
        s.groupby("basin")
        .agg(
            storms=("storm_id", "nunique"),
            fixes=("storm_id", "size"),
            fixes_all_cloud=("all_cloud", "sum"),
        )
        .reset_index()
        .assign(category="all")
    )
    return pd.concat([table, totals], ignore_index=True).sort_values(
        ["basin", "category"]
    )


def quadrant_use(df: pd.DataFrame, mode: str) -> np.ndarray:
    """Quadrants that enter an analysis, (n, 4) booleans in the order r_ne..r_se.

    all         every quadrant with a radius (cloud or r_out, D016)
    cloud_only  quadrants whose radius comes from clouds (letter C)
    """
    radii = np.isfinite(df[RADIUS_COLUMNS].to_numpy(float))
    if mode == "all":
        return radii
    if mode == "cloud_only":
        source = df["radius_source"].fillna("WWWW").str.pad(4, fillchar="W")
        cloud = np.column_stack([source.str[i].eq("C") for i in range(4)])
        return radii & cloud
    raise ValueError(f"quadrant mode must be all or cloud_only: {mode}")


def fix_use(df: pd.DataFrame, mode: str) -> np.ndarray:
    """Fixes that enter an analysis of whole-storm quantities (Rp, A, S, D, V).

    all: every fix with its four radii; cloud_only: CCCC fixes.
    """
    return quadrant_use(df, mode).all(axis=1)
