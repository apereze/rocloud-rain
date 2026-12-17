"""Figure 2: radial profiles of rain rate by quadrant and by intensity category.

    python figures/fig02_profiles.py

Reads   data/interim/rain_rings.npz (step 02), data/processed/fixes.csv (step 01)
Writes  figures/data/fig02_quadrants_{NA,EP}.csv   rate and n per ring and quadrant
        figures/data/fig02_categories_{NA,EP}.csv  rate and n per ring and category
        figures/data/fig02_labels.tex               y limits of the two rows
        figures/data/fig02_notes.txt                numbers for text and caption

Rate of a ring = sum of (6-h accumulation x cell area) / sum of cell area / 6 h,
over every fix and cell of the group: an area-weighted mean rate in mm h-1,
dry cells included. Only quadrants whose radius comes from clouds (letter C of
radius_source, D007) enter, both in the quadrant and in the category profiles.
A ring is drawn only where at least min_fixes_per_ring fixes have area in it;
beyond that the curve stops (no zeros are added beyond the footprint).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from rocloud_rain.config import ROOT, load_config
from rocloud_rain.geometry import QUADRANTS
from rocloud_rain.io import read_flagged_fixes

BASINS = ["NA", "EP"]
HOURS = 6.0  # accumulation window


def nice_max(x: float) -> float:
    """Upper axis limit: next multiple of 1, 2 or 5 times a power of ten."""
    p = 10 ** np.floor(np.log10(x))
    for m in (1, 2, 2.5, 5, 10):
        if m * p >= x * 1.05:
            return m * p
    return 10 * p


def load(cfg):
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    z = np.load(data_dir / "interim" / "rain_rings.npz")
    keys = pd.DataFrame(
        {"storm_id": z["storm_id"], "time": pd.to_datetime(z["time"]), "row": 0}
    )
    keys["row"] = np.arange(len(keys))
    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    fx = keys.merge(fixes, on=["storm_id", "time"], how="left", validate="1:1")
    source = fx["radius_source"].fillna("WWWW")
    cloud = np.column_stack([source.str[i].eq("C") for i in range(4)])
    ok = z["found"] & fx["in_sample"].fillna(False).to_numpy(bool)
    return z, fx, cloud, ok


def profile(rain, area, weight):
    """Pooled rate (mm h-1) and number of fixes with area, per ring.

    rain, area: (n_fix, 4, n_ring); weight: (n_fix, 4) booleans of the quadrants
    that enter.
    """
    w = weight[:, :, None]
    r = (rain * w).sum(axis=(0, 1))
    a = (area * w).sum(axis=(0, 1))
    n = ((area * w).sum(axis=1) > 0).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        rate = r / a / HOURS
    return rate, n


def main() -> None:
    cfg = load_config()
    rc = cfg["rainfall"]
    out = ROOT / "figures" / "data"
    out.mkdir(parents=True, exist_ok=True)
    z, fx, cloud, ok = load(cfg)
    width = float(z["ring_width_km"])
    n_ring = z["area"].shape[2]
    r_mid = (np.arange(n_ring) + 0.5) * width
    keep_r = r_mid <= rc["profile_max_km"]
    min_n = int(rc["min_fixes_per_ring"])
    rain, area = z["rain"], z["area"]

    notes, ymax = [], {"q": 0.0, "c": 0.0}

    def series(sel, weight, name, table):
        rate, n = profile(rain[sel], area[sel], weight[sel])
        rate = np.where((n >= min_n) & keep_r, rate, np.nan)
        table[name] = rate
        table[f"n_{name}"] = n
        good = np.isfinite(rate)
        if good.any():
            k = np.nanargmax(rate)
            below = np.flatnonzero(good & (rate < 1.0) & (r_mid > r_mid[k]))
            r1 = f"{r_mid[below[0]]:.0f}" if below.size else "-"
            notes.append(
                f"{name:4s} fixes={int(sel.sum()):5d} peak={rate[k]:6.2f} mm/h at "
                f"{r_mid[k]:.0f} km; first ring < 1 mm/h at {r1} km; "
                f"last ring with n>={min_n}: {r_mid[good][-1]:.0f} km"
            )
        return np.nanmax(rate) if good.any() else 0.0

    for basin in BASINS:
        in_basin = ok & fx["basin"].eq(basin).to_numpy()
        tq = pd.DataFrame({"r": r_mid})
        notes.append(f"--- {basin}: quadrants (cloud quadrants only)")
        for i, q in enumerate(QUADRANTS):
            only_q = np.zeros_like(cloud)
            only_q[:, i] = cloud[:, i]
            m = series(in_basin & cloud[:, i], only_q, f"R{q.upper()}", tq)
            ymax["q"] = max(ymax["q"], m)
        tc = pd.DataFrame({"r": r_mid})
        notes.append(f"--- {basin}: categories (cloud quadrants pooled)")
        for cat in cfg["categories_kt"]:
            sel = in_basin & fx["category"].eq(cat).to_numpy()
            m = series(sel, cloud, cat, tc)
            ymax["c"] = max(ymax["c"], m)
        tq[keep_r].to_csv(
            out / f"fig02_quadrants_{basin}.csv",
            index=False,
            float_format="%.4f",
            na_rep="nan",
        )
        tc[keep_r].to_csv(
            out / f"fig02_categories_{basin}.csv",
            index=False,
            float_format="%.4f",
            na_rep="nan",
        )

    labels = [
        f"\\newcommand{{\\ymaxQ}}{{{nice_max(ymax['q']):g}}}",
        f"\\newcommand{{\\ymaxC}}{{{nice_max(ymax['c']):g}}}",
        f"\\newcommand{{\\xmaxP}}{{{rc['profile_max_km']:g}}}",
    ]
    (out / "fig02_labels.tex").write_text("\n".join(labels) + "\n", encoding="utf-8")
    (out / "fig02_notes.txt").write_text("\n".join(notes) + "\n", encoding="utf-8")
    print("\n".join(notes))


if __name__ == "__main__":
    main()
