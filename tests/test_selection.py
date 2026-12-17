import numpy as np
import pandas as pd
import pytest

from rocloud_rain.config import load_config
from rocloud_rain.geometry import LandMask, great_circle_km
from rocloud_rain.io import read_fixes
from rocloud_rain.selection import flag_fixes, storms_only_through_w


def square(lon0, lon1, lat0, lat1, step=0.1):
    """Closed square ring densified like a Natural Earth coastline."""
    xs, ys = np.arange(lon0, lon1, step), np.arange(lat0, lat1, step)
    ring = np.vstack(
        [
            np.column_stack([xs, np.full_like(xs, lat0)]),
            np.column_stack([np.full_like(ys, lon1), ys]),
            np.column_stack([xs[::-1] + step, np.full_like(xs, lat1)]),
            np.column_stack([np.full_like(ys, lon0), ys[::-1] + step]),
        ]
    )
    return np.vstack([ring, ring[:1]])


@pytest.fixture(scope="module")
def cfg():
    return load_config()


@pytest.fixture(scope="module")
def land():
    return LandMask([square(-100, -90, 15, 25)], ["Testland"])


def test_great_circle_one_degree():
    assert great_circle_km(0.0, 0.0, 1.0, 0.0) == pytest.approx(111.195, abs=0.01)


def test_circle_touches(land):
    # (20N, 80W) is 10 degrees of longitude east of the coast at 90W: ~1045 km
    d = great_circle_km(20.0, -80.0, 20.0, -90.0)
    lat, lon = [20.0, 20.0, 20.0, 20.0], [-95.0, -80.0, -80.0, -80.0]
    radius = [10.0, d - 20, d + 20, np.nan]
    assert list(land.circle_touches(lat, lon, radius)) == [True, False, True, False]


def test_read_fixes(tmp_path):
    csv = tmp_path / "fixes.csv"
    pd.DataFrame(
        {
            "storm_id": ["AL011999", "EP021999", "CP032013"],
            "time": ["1999-06-11 18:00:00"] * 3,
            "vmax_ms": [30 * 0.514444, 35 * 0.514444, 100 * 0.514444],
            "r_ne": [1.0, 1.0, np.nan],
            "r_nw": [1.0] * 3,
            "r_sw": [1.0] * 3,
            "r_se": [1.0] * 3,
            "r_mean": [1.0, 1.0, np.nan],
        }
    ).to_csv(csv, index=False)
    df = read_fixes(csv)
    assert list(df["basin"]) == ["NA", "EP", "EP"]
    assert list(df["vmax_kt"]) == [30, 35, 100]
    assert list(df["has_radii"]) == [True, True, False]


def make_fixes():
    rows = [
        # storm A: reaches land at the second fix
        ("AL012010", "2010-06-25 00:00", 20.0, -80.0, 50, 300.0, "CCCC"),
        ("AL012010", "2010-06-25 06:00", 20.0, -86.0, 60, 600.0, "CCCC"),
        (
            "AL012010",
            "2010-06-25 09:30",
            20.0,
            -88.0,
            60,
            600.0,
            "CCCC",
        ),  # special record
        # storm B: far from land, near land only as extratropical
        ("AL022010", "2010-07-01 00:00", 30.0, -60.0, 40, 500.0, "CCCC"),
        ("AL022010", "2010-07-01 06:00", 25.0, -88.0, 40, 500.0, "CCCC"),
        # storm C: reaches land only through a fix with a W quadrant
        ("EP012010", "2010-08-01 00:00", 20.0, -103.0, 25, 400.0, "WWCC"),
        # storm D: reaches land in December (out of period)
        ("AL032010", "2010-12-01 00:00", 20.0, -95.0, 40, 400.0, "CCCC"),
    ]
    df = pd.DataFrame(
        rows,
        columns=[
            "storm_id",
            "time",
            "lat",
            "lon",
            "vmax_kt",
            "r_mean",
            "radius_source",
        ],
    )
    df["time"] = pd.to_datetime(df["time"])
    df["vmax_kt"] = df["vmax_kt"].astype("Int64")
    df["basin"] = df["storm_id"].str[:2].map({"AL": "NA", "EP": "EP"})
    df["has_radii"] = True
    return df


def test_flag_fixes(cfg, land):
    fixes = make_fixes()
    status = pd.DataFrame(
        {
            "storm_id": ["AL022010"],
            "time": pd.to_datetime(["2010-07-01 06:00"]),
            "usa_status": ["EX"],
        }
    )
    df = flag_fixes(fixes, cfg, status, land)
    assert list(df["synoptic"]) == [True, True, False, True, True, True, True]
    assert list(df["status_ok"]) == [True, True, True, True, False, True, True]
    assert list(df["in_period"]) == [True] * 6 + [False]
    # A, C in the sample (A also its fix that does not touch land); B and D out
    assert list(df["in_sample"]) == [True, True, False, False, False, True, False]
    assert list(df["category"][:2]) == ["TS", "TS"]
    assert storms_only_through_w(df) == ["EP012010"]
