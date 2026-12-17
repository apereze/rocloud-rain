"""Flags of every fix and the storm sample of the article (workflow step 01)."""

from __future__ import annotations

import pandas as pd

from rocloud_rain.config import categorize
from rocloud_rain.geometry import LandMask


def flag_fixes(
    fixes: pd.DataFrame, cfg: dict, status: pd.DataFrame | None, land: LandMask
) -> pd.DataFrame:
    """Add one boolean column per criterion; nothing is dropped.

    synoptic     00/06/12/18 UTC and minute 0 (C50)
    in_period    year and month of the analysis
    status_ok    IBTrACS usa_status not in the excluded list (C04); True if unmatched
    usable       synoptic & in_period & status_ok & has_radii
    touches_land circle of radius Rp reaches the land mask (C59)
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
    rp = df[cfg["tracks"]["size_radius"]]
    df["touches_land"] = land.circle_touches(df["lat"], df["lon"], rp) & df["usable"]
    df["all_cloud"] = df["radius_source"].eq("CCCC")

    storms = df.loc[df["touches_land"], "storm_id"].unique()
    df["in_sample"] = df["usable"] & df["storm_id"].isin(storms)
    return df


def storms_only_through_w(df: pd.DataFrame) -> list[str]:
    """Storms whose land-touching fixes all have a W quadrant in radius_source.

    These enter the sample only because a quadrant without cloud took r_out.
    """
    touch = df[df["touches_land"]]
    has_w = touch["radius_source"].fillna("").str.contains("W")
    by_storm = has_w.groupby(touch["storm_id"]).all()
    return sorted(by_storm[by_storm].index)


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
