"""Figure 2: radial profiles of rain rate by quadrant and by intensity category.

    python figures/fig02_profiles.py

Reads   data/interim/rain_rings.npz (step 02), data/processed/fixes.csv (step 01)
Writes  build/figdata/fig02_quadrants_{NA,EP}.csv   rate and n per ring and quadrant
        build/figdata/fig02_categories_{NA,EP}.csv  rate and n per ring and category
        build/figdata/fig02_labels.tex               y limits of the two rows
        article/v5/notes/fig02_notes.txt  numbers for text and caption

Rate of a ring = sum of (6-h accumulation x cell area) / sum of cell area / 6 h,
over every fix and cell of the group: an area-weighted mean rate in mm h-1,
dry cells included. Quadrants as quadrants.main (D016: all quadrants, cloud or
r_out), both in the quadrant and in the category profiles; the notes repeat
the peaks with quadrants.sensitivity (cloud quadrants only).
A ring is drawn only where at least min_fixes_per_ring fixes have area in it;
beyond that the curve stops (no zeros are added beyond the footprint).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from rocloud_rain.config import ROOT, load_config, out_dirs
from rocloud_rain.geometry import QUADRANTS
from rocloud_rain.io import read_flagged_fixes
from rocloud_rain.selection import quadrant_use

BASINS = ["NA", "EP"]
HOURS = 6.0  # accumulation window


def nice_max(x: float) -> float:
    """Upper axis limit: smallest 'round' value at least 5 % above x."""
    p = 10 ** np.floor(np.log10(x))
    for m in (1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10):
        if m * p >= x * 1.05:
            return m * p
    return 10 * p


def load(cfg, mode):
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    z = np.load(data_dir / "interim" / "rain_rings.npz")
    keys = pd.DataFrame(
        {"storm_id": z["storm_id"], "time": pd.to_datetime(z["time"]), "row": 0}
    )
    keys["row"] = np.arange(len(keys))
    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    fx = keys.merge(fixes, on=["storm_id", "time"], how="left", validate="1:1")
    cloud = quadrant_use(fx, mode)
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
    dirs = out_dirs(cfg)
    out, notes_dir = dirs["figdata"], dirs["notes"]
    mode, sens = cfg["quadrants"]["main"], cfg["quadrants"]["sensitivity"]
    z, fx, cloud, ok = load(cfg, mode)
    cloud_s = quadrant_use(fx, sens)
    width = float(z["ring_width_km"])
    n_ring = z["area"].shape[2]
    r_mid = (np.arange(n_ring) + 0.5) * width
    keep_r = r_mid <= rc["profile_max_km"]
    min_n = int(rc["min_fixes_per_ring"])
    rain, area = z["rain"], z["area"]

    notes, ymax = [], {"q": 0.0, "c": 0.0}

    def series(sel, weight, name, table, sel_s, weight_s):
        rate, n = profile(rain[sel], area[sel], weight[sel])
        rate_s, _ = profile(rain[sel_s], area[sel_s], weight_s[sel_s])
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
                f"last ring with n>={min_n}: {r_mid[good][-1]:.0f} km | "
                f"{sens}: inner ring {rate_s[0]:.2f} mm/h"
            )
        return np.nanmax(rate) if good.any() else 0.0

    for basin in BASINS:
        in_basin = ok & fx["basin"].eq(basin).to_numpy()
        tq = pd.DataFrame({"r": r_mid})
        notes.append(f"--- {basin}: quadrants ({mode})")
        for i, q in enumerate(QUADRANTS):
            only_q = np.zeros_like(cloud)
            only_q[:, i] = cloud[:, i]
            only_s = np.zeros_like(cloud_s)
            only_s[:, i] = cloud_s[:, i]
            m = series(
                in_basin & cloud[:, i],
                only_q,
                f"R{q.upper()}",
                tq,
                in_basin & cloud_s[:, i],
                only_s,
            )
            ymax["q"] = max(ymax["q"], m)
        tc = pd.DataFrame({"r": r_mid})
        notes.append(f"--- {basin}: categories ({mode}, quadrants pooled)")
        for cat in cfg["categories_kt"]:
            sel = in_basin & fx["category"].eq(cat).to_numpy()
            m = series(sel, cloud, cat, tc, sel, cloud_s)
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
    (notes_dir / "fig02_notes.txt").write_text(
        "\n".join(notes) + "\n", encoding="utf-8"
    )
    print("\n".join(notes))


if __name__ == "__main__":
    main()
