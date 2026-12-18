"""Analysis parameters (config/analysis.yaml) and local paths (config/paths.yaml)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[2]


def load_config(
    analysis: str | Path | None = None, paths: str | Path | None = None
) -> dict:
    """Read the parameters and, if present, the local paths under cfg["paths"]."""
    analysis = Path(analysis) if analysis else ROOT / "config" / "analysis.yaml"
    paths = Path(paths) if paths else ROOT / "config" / "paths.yaml"
    cfg = yaml.safe_load(analysis.read_text(encoding="utf-8"))
    local = paths.read_text(encoding="utf-8") if paths.exists() else "{}"
    cfg["paths"] = resolve_paths(yaml.safe_load(local) or {})
    check_config(cfg)
    return cfg


def resolve_paths(paths: dict) -> dict:
    """Relative paths of paths.yaml are relative to the repository root.

    So the default layout (data/external/rocloud, data/external/ibtracs, ...)
    works from any working directory; absolute paths are kept.
    """
    out = {}
    for key, value in paths.items():
        if isinstance(value, str) and value and not Path(value).is_absolute():
            value = str(ROOT / value)
        out[key] = value
    return out


def out_dirs(cfg: dict) -> dict[str, Path]:
    """Output folders (created if missing).

    article  final figures of the manuscript (PDF for the journal, PNG for Word)
    extra    sensitivity versions of the figures, not in the manuscript
    notes    numbers of each figure for the text and the captions
    figdata  tables and .tex fragments that pgfplots draws
    tex      LaTeX auxiliary files (.aux, .log)
    diag     diagnostics that are not figures of the paper
    """
    o = cfg.get("output", {})
    art = ROOT / o.get("article_dir", "article/v5")
    build = ROOT / o.get("build_dir", "build")
    dirs = {
        "article": art,
        "extra": art / "extra",
        "notes": art / "notes",
        "figdata": build / "figdata",
        "tex": build / "tex",
        "diag": build / "diag",
    }
    for d in dirs.values():
        d.mkdir(parents=True, exist_ok=True)
    return dirs


def check_config(cfg: dict) -> None:
    """Fail early on parameters that would silently give wrong results."""
    y0, y1 = cfg["period"]["start_year"], cfg["period"]["end_year"]
    if y0 > y1:
        raise ValueError(f"period: start_year {y0} > end_year {y1}")
    # categories must tile the wind axis without gaps or overlaps
    bounds = sorted(cfg["categories_kt"].values())
    for (_, hi), (lo, _) in zip(bounds[:-1], bounds[1:], strict=True):
        if hi != lo:
            raise ValueError(f"categories_kt: gap or overlap at {hi} / {lo} kt")
    for name, (lon0, lon1, lat0, lat1) in cfg["regions"].items():
        if not (lon0 < lon1 and lat0 < lat1):
            raise ValueError(
                f"region {name}: bounds must be [lon_min, lon_max, lat_min, lat_max]"
            )


def categorize(wind_kt, categories: dict) -> np.ndarray:
    """Category label of each wind (kt); intervals are [lower, upper). Missing -> ''."""
    wind = np.asarray(wind_kt, dtype=float)
    out = np.full(wind.shape, "", dtype=object)
    for name, (lo, hi) in categories.items():
        out[(wind >= lo) & (wind < hi)] = name
    return out


if __name__ == "__main__":  # shell variables for scripts/compilar_figuras.sh
    _cfg = load_config()
    _d = out_dirs(_cfg)
    print(f'ARTICLE="{_d["article"]}"; EXTRA_DIR="{_d["extra"]}"; TEXAUX="{_d["tex"]}"')
    print(f'EXTRA="{" ".join(_cfg.get("output", {}).get("extra_figures", []))}"')
