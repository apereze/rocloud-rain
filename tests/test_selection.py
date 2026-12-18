import numpy as np
import pandas as pd
import pytest

from rocloud_rain.config import load_config
from rocloud_rain.geometry import (
    LandMask,
    _keep_parts,
    bearing_deg,
    great_circle_km,
    quadrant_index,
)
from rocloud_rain.io import _per_record, read_fixes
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
        # storm C: land is east; it reaches land only through NE and SE, both W
        ("EP012010", "2010-08-01 00:00", 20.0, -103.0, 25, 400.0, "WCCW"),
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
    for q in ("r_ne", "r_nw", "r_sw", "r_se"):
        df[q] = df["r_mean"]
    df.loc[5, ["r_nw", "r_sw"]] = 100.0  # storm C: cloud quadrants face the ocean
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


def test_per_record_atcf():
    two_d = np.array([["", "AL092005"], ["EP012010", "EP012010"]], dtype=object)
    assert _per_record(two_d, (2, 2)) is two_d
    one_d = np.array(["AL092005", "EP012010"], dtype=object)
    assert _per_record(one_d, (2, 3)).shape == (2, 3)
    with pytest.raises(ValueError):
        _per_record(one_d, (3, 2))


def test_bearing_and_quadrant():
    lat0, lon0 = 20.0, -100.0
    b = bearing_deg(lat0, lon0, [21, 20, 19, 20], [-100, -99, -100, -101])
    assert b == pytest.approx([0, 89.83, 180, 270.17], abs=0.05)
    # NE [0, 90), SE [90, 180), SW [180, 270), NW [270, 360); index of r_ne..r_se
    assert list(quadrant_index([45, 135, 225, 315, 0, 90])) == [0, 3, 2, 1, 0, 3]


def test_quadrants_touch(land):
    # land is east of the centre: ~313 km away; only NE and SE can reach it
    lat, lon = [20.0, 20.0, 20.0], [-103.0, -103.0, -95.0]
    radii = [
        [100.0, 700.0, 700.0, 100.0],  # mean 400 reaches land, quadrants do not
        [400.0, 50.0, 50.0, 50.0],  # only NE reaches land
        [10.0, 10.0, 10.0, 10.0],  # centre on land
    ]
    centre, touch = land.quadrants_touch(lat, lon, radii)
    assert list(centre) == [False, False, True]
    assert touch[0].tolist() == [False] * 4
    assert touch[1].tolist() == [True, False, False, False]
    assert land.circle_touches(lat[:1], lon[:1], [400.0]).tolist() == [True]


class _Part:
    """Minimal stand-in for a shapely Polygon (area, exterior, centroid)."""

    def __init__(self, ring):
        self.ring = np.asarray(ring, float)
        self.area = float(np.ptp(self.ring[:, 0]) * np.ptp(self.ring[:, 1]))
        self.exterior = type("Ring", (), {"coords": self.ring})()
        x, y = self.ring.mean(axis=0)
        self.centroid = type("Pt", (), {"x": x, "y": y})()


def test_keep_parts():
    land_cfg = {"continental_admin": ["Testland"], "max_island_distance_km": 150}
    main = _Part(square(-100, -90, 15, 25))
    near = _Part(square(-89, -88.9, 20, 20.1))  # ~105 km off the coast
    far = _Part(square(-80, -79.9, 20, 20.1))  # ~1000 km off the coast
    kept, dropped = _keep_parts("Testland", [near, main, far], land_cfg)
    assert kept == [main, near]
    assert [d["admin"] for d in dropped] == ["Testland"]
    kept, dropped = _keep_parts("Islandland", [near, far], land_cfg)
    assert len(kept) == 2 and dropped == []


def test_read_dat(tmp_path):
    from dat_writer import write_dat

    from rocloud_rain.io import read_dat

    df = pd.DataFrame(
        {
            "storm_id": ["AL012010", "AL012010", "EP022011"],
            "storm_name": ["ALEX", "ALEX", "BEATRIZ"],
            "time": pd.to_datetime(
                ["2010-06-25 18:00", "2010-06-26 00:00", "2011-06-20 06:00"]
            ),
            "lat": [16.1, 16.5, 15.0],
            "lon": [-84.0, -85.1, -100.2],
            "vmax_kt": [25, 30, 55],
            "pmin_hpa": [1005, 1003, np.nan],
            "r_ne": [512.34, np.nan, 300.0],
            "r_nw": [400.0, np.nan, 2500.25],
            "r_sw": [333.33, np.nan, 300.0],
            "r_se": [222.22, np.nan, 310.0],
            "r_mean": [366.97, np.nan, 852.56],
            "asymmetry": [0.57, np.nan, 0.88],  # missing overflows its column
            "dispersion": [1.25, np.nan, 0.3],
            "solidity": [0.4, np.nan, 0.5],
            "rpb_ne": [100.0, np.nan, 0.0],
            "rpb_nw": [np.nan] * 3,
            "rpb_sw": [np.nan] * 3,
            "rpb_se": [np.nan] * 3,
            "rpb_mean": [np.nan] * 3,
            "n_quadrants": [4, 0, 3],
            "radius_source": ["CCCC", "----", "CWCC"],
        }
    )
    write_dat(
        df[df.storm_id.str.startswith("AL")], tmp_path / "NA_TCSize_1998_2025.dat"
    )
    write_dat(
        df[df.storm_id.str.startswith("EP")], tmp_path / "EP_TCSize_1998_2025.dat"
    )
    r = read_dat(tmp_path)
    assert list(r["storm_id"]) == ["AL012010", "AL012010", "EP022011"]
    assert list(r["basin"]) == ["NA", "NA", "EP"]
    assert r.loc[0, "r_ne"] == pytest.approx(512.34)
    assert r.loc[2, "r_nw"] == pytest.approx(2500.25)
    assert np.isnan(r.loc[1, "asymmetry"]) and np.isnan(r.loc[2, "pmin_hpa"])
    assert list(r["has_radii"]) == [True, False, True]
    assert list(r["vmax_kt"]) == [25, 30, 55]
    assert r.loc[0, "vmax_ms"] == pytest.approx(25 * 0.514444)
    assert pd.isna(r.loc[1, "radius_source"]) and r.loc[2, "radius_source"] == "CWCC"
