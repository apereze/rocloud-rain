"""Figure 4: mean radius Rp against the rain volume over land inside the footprint.

    python figures/fig04_land_volume.py

Reads   data/interim/rain_rings.npz (step 02), data/processed/fixes.csv (step 01)
Writes  build/figdata/fig04_{NA,EP}.csv       r_mean, land volume, category per fix
        build/figdata/fig04_labels.tex        axis limits and number of fixes
        build/figdata/fig04_beyond500.csv     share of the rain beyond the fixed
                                             radius, with bootstrap intervals
        article/v5/notes/fig04_notes.txt  numbers for text and caption

Land volume of a fix: V_land = sum of P_i a_i over the cells inside the
footprint whose centre is over the land of the selection (Mexico, Central
America, Caribbean), P_i the 6-h MSWEP accumulation (mm), a_i the cell area
(km2); 1 mm km2 = 1e-6 km3, so V_land is in km3 per 6 h. Quadrants and fixes as
quadrants.main (D016: all quadrants, cloud or r_out). Drawn: the fixes whose
footprint covers land.

Numbers for the text (no figure): share of the footprint rain (all and over
land) that falls beyond fixed_radius_km from the centre, i.e. that a method of
fixed radius would miss; ratio of sums over the fixes of a group. Confidence
intervals: percentile bootstrap over storms (all fixes of a resampled storm
enter together), statistics.bootstrap_n resamples.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from rocloud_rain.config import ROOT, load_config, out_dirs
from rocloud_rain.io import read_flagged_fixes
from rocloud_rain.selection import fix_use, quadrant_use

BASINS = ["NA", "EP"]
MM_KM2_TO_KM3 = 1e-6


def nice_max(x: float) -> float:
    p = 10 ** np.floor(np.log10(x))
    for m in (1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10):
        if m * p >= x * 1.02:
            return m * p
    return 10 * p


def storm_bootstrap(storm, num, den, n_boot, ci, rng):
    """Ratio sum(num)/sum(den) and its percentile interval, resampling storms."""
    codes, uniq = pd.factorize(storm)
    s_num = np.bincount(codes, weights=num, minlength=len(uniq))
    s_den = np.bincount(codes, weights=den, minlength=len(uniq))
    k = len(uniq)
    counts = rng.multinomial(k, np.full(k, 1.0 / k), size=n_boot)
    boot = (counts @ s_num) / (counts @ s_den)
    lo, hi = np.percentile(boot, [(100 - ci) / 2, 100 - (100 - ci) / 2])
    return s_num.sum() / s_den.sum(), lo, hi, k


def main() -> None:
    cfg = load_config()
    rc, st = cfg["rainfall"], cfg["statistics"]
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    dirs = out_dirs(cfg)
    out, notes_dir = dirs["figdata"], dirs["notes"]
    rng = np.random.default_rng(st["seed"])
    mode = cfg["quadrants"]["main"]

    z = np.load(data_dir / "interim" / "rain_rings.npz")
    keys = pd.DataFrame({"storm_id": z["storm_id"], "time": pd.to_datetime(z["time"])})
    keys["row"] = np.arange(len(keys))
    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    df = keys.merge(fixes, on=["storm_id", "time"], how="left", validate="1:1")
    keep = z["found"] & df["in_sample"].fillna(False).to_numpy(bool)
    keep &= fix_use(df, mode)
    df = df[keep].reset_index(drop=True)
    rows = df["row"].to_numpy()
    use_q = quadrant_use(df, mode)[:, :, None]

    width = float(z["ring_width_km"])
    k500 = int(round(rc["fixed_radius_km"] / width))  # rings 0..k500-1: r < 500 km
    rain = z["rain"][rows] * use_q
    land_rain = z["land_rain"][rows] * use_q
    land_area = z["land_area"][rows] * use_q
    df["volume"] = rain.sum(axis=(1, 2)) * MM_KM2_TO_KM3
    df["volume_beyond"] = rain[:, :, k500:].sum(axis=(1, 2)) * MM_KM2_TO_KM3
    df["land_volume"] = land_rain.sum(axis=(1, 2)) * MM_KM2_TO_KM3
    df["land_beyond"] = land_rain[:, :, k500:].sum(axis=(1, 2)) * MM_KM2_TO_KM3
    df["over_land"] = land_area.sum(axis=(1, 2)) > 0
    df["reaches_beyond"] = df[["r_ne", "r_nw", "r_sw", "r_se"]].max(axis=1) >= (
        rc["fixed_radius_km"]
    )

    order = {c: i for i, c in enumerate(cfg["categories_kt"])}
    notes = [f"quadrants: {mode}; fixed radius {rc['fixed_radius_km']} km"]
    for basin in BASINS:
        d = df[(df["basin"] == basin) & df["over_land"]].copy()
        d["k"] = d["category"].map(order)
        d = d.sort_values("k")  # weaker first, so that hurricanes are drawn on top
        # %.6g: small volumes keep their digits (a fixed %.4f made rows at 1e-4)
        d[["r_mean", "land_volume", "category"]].to_csv(
            out / f"fig04_{basin}.csv", index=False, float_format="%.6g"
        )
        rho, _ = spearmanr(d["r_mean"], d["land_volume"])
        notes.append(
            f"{basin}: fixes over land {len(d)}, Spearman rho(Rp, V_land) = {rho:.2f}; "
            f"V_land median {d['land_volume'].median():.3f}, p90 "
            f"{d['land_volume'].quantile(0.9):.3f}, max {d['land_volume'].max():.3f} "
            "km3/6h"
        )
        for cat, g in d.groupby("category", sort=False):
            rho_c, _ = spearmanr(g["r_mean"], g["land_volume"])
            notes.append(
                f"  {cat:4s} n={len(g):5d} Rp median {g['r_mean'].median():5.0f} km, "
                f"V_land median {g['land_volume'].median():.3f} km3/6h, rho {rho_c:.2f}"
            )

    # numbers for the text: rain beyond the fixed radius, bootstrap over storms
    table = []
    groups = [("all", df["basin"].notna())] + [(b, df["basin"].eq(b)) for b in BASINS]
    for name, in_group in groups:
        for cat in ["all", *cfg["categories_kt"]]:
            sel = in_group & (df["category"].eq(cat) if cat != "all" else True)
            g = df[sel]
            gl = g[g["over_land"]]
            for what, gg, num, den in (
                ("footprint rain", g, "volume_beyond", "volume"),
                ("rain over land", gl, "land_beyond", "land_volume"),
            ):
                if len(gg) == 0 or gg[den].sum() == 0:
                    continue
                r, lo, hi, n_st = storm_bootstrap(
                    gg["storm_id"],
                    gg[num].to_numpy(),
                    gg[den].to_numpy(),
                    st["bootstrap_n"],
                    st["ci_percent"],
                    rng,
                )
                table.append(
                    {
                        "basin": name,
                        "category": cat,
                        "quantity": what,
                        "share_beyond": r,
                        "ci_low": lo,
                        "ci_high": hi,
                        "fixes": len(gg),
                        "storms": n_st,
                    }
                )
            r, lo, hi, n_st = storm_bootstrap(
                g["storm_id"],
                g["reaches_beyond"].to_numpy(float),
                np.ones(len(g)),
                st["bootstrap_n"],
                st["ci_percent"],
                rng,
            )
            table.append(
                {
                    "basin": name,
                    "category": cat,
                    "quantity": "fixes with a radius beyond",
                    "share_beyond": r,
                    "ci_low": lo,
                    "ci_high": hi,
                    "fixes": len(g),
                    "storms": n_st,
                }
            )
    tb = pd.DataFrame(table)
    tb.to_csv(out / "fig04_beyond500.csv", index=False, float_format="%.4f")
    notes.append(
        f"--- share beyond {rc['fixed_radius_km']} km "
        f"({st['ci_percent']} % CI, bootstrap over storms, n={st['bootstrap_n']})"
    )
    for _, t in tb.iterrows():
        notes.append(
            f"{t['basin']:3s} {t['category']:4s} {t['quantity']:27s} "
            f"{100 * t['share_beyond']:5.1f} % [{100 * t['ci_low']:5.1f}, "
            f"{100 * t['ci_high']:5.1f}]  fixes {t['fixes']}, storms {t['storms']}"
        )

    land = df[df["over_land"]]
    # log axis (fig04.tex; fig04_linear.tex is the extra linear version):
    # from rainfall.fig04_log_min_km3 to the next decade
    v = land["land_volume"]
    ymin_log = float(rc["fig04_log_min_km3"])
    ymax_log = nice_max(v.max())
    notes.append(
        f"log axis {ymin_log:g}-{ymax_log:g} km3/6h: {int((v < ymin_log).sum())} "
        f"of {len(v)} fixes over land below it are not drawn "
        f"({100 * (v < ymin_log).mean():.1f} %; {int((v == 0).sum())} with V_land = 0)"
    )
    labels = [
        f"\\newcommand{{\\yminL}}{{{ymin_log:g}}}",
        f"\\newcommand{{\\ymaxL}}{{{ymax_log:g}}}",
        f"\\newcommand{{\\xmaxV}}{{{nice_max(land['r_mean'].max()):g}}}",
        f"\\newcommand{{\\ymaxV}}{{{nice_max(land['land_volume'].max()):g}}}",
    ] + [
        f"\\newcommand{{\\n{b}}}{{{int(land['basin'].eq(b).sum()):,}}}" for b in BASINS
    ]
    (out / "fig04_labels.tex").write_text("\n".join(labels) + "\n", encoding="utf-8")
    (notes_dir / "fig04_notes.txt").write_text(
        "\n".join(notes) + "\n", encoding="utf-8"
    )
    print("\n".join(notes))


if __name__ == "__main__":
    main()
