import copy

import numpy as np
import pytest

from rocloud_rain.config import categorize, check_config, load_config, out_dirs


@pytest.fixture(scope="module")
def cfg():
    return load_config()


def test_config_loads(cfg):
    assert set(cfg["regions"]) == {"R1", "R2", "R3", "R4"}
    assert cfg["period"]["months"] == [5, 6, 7, 8, 9, 10, 11]


def test_category_boundaries(cfg):
    # best-track winds and the Saffir-Simpson limits in knots
    wind = [25, 33, 34, 63, 64, 95, 96, 160, np.nan]
    expected = ["TD", "TD", "TS", "TS", "H12", "H12", "H35", "H35", ""]
    assert list(categorize(wind, cfg["categories_kt"])) == expected


def test_overlapping_categories_rejected(cfg):
    bad = copy.deepcopy(cfg)
    bad["categories_kt"]["TS"] = [34, 65]  # overlaps H12
    with pytest.raises(ValueError):
        check_config(bad)


def test_bad_region_rejected(cfg):
    bad = copy.deepcopy(cfg)
    bad["regions"]["R1"] = [-88.0, -92.0, 19.0, 23.0]  # lon_min > lon_max
    with pytest.raises(ValueError):
        check_config(bad)


def test_resolve_paths():
    from rocloud_rain.config import ROOT, resolve_paths

    out = resolve_paths(
        {"rel": "data/external/rocloud", "abs": "/mnt/d/x", "none": None}
    )
    assert out["rel"] == str(ROOT / "data" / "external" / "rocloud")
    assert out["abs"] == "/mnt/d/x" and out["none"] is None


def test_out_dirs(cfg, tmp_path):
    local = copy.deepcopy(cfg)
    local["output"] = {
        "article_dir": str(tmp_path / "a"),
        "build_dir": str(tmp_path / "b"),
    }
    d = out_dirs(local)
    assert d["notes"] == tmp_path / "a" / "notes" and d["notes"].is_dir()
    assert d["figdata"] == tmp_path / "b" / "figdata" and d["tex"].is_dir()
