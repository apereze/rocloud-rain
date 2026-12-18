"""Figures 5 and 6: where the extreme 6-h rain falls inside the footprint.

    python figures/fig05_06_extremes.py

Reads   data/interim/extremes_rings.npz (step 04), data/interim/rain_rings.npz
        (step 02, cells per ring), data/processed/fixes.csv (step 01)
Writes  build/figdata/fig05_sectors_{all,land}.tex   one coloured sector per
            basin, category, quadrant and 200-km ring (drawn by body_fig05.tex)
        build/figdata/fig05_labels_{all,land}.tex    totals and colour bar
        build/figdata/fig06_hist_{all,land}_{NA,EP}.csv  % per 100-km bin and
            category (stacked bars)
        build/figdata/fig06_box_{all,land}.tex       box of the distances
        article/v5/notes/fig05_06_notes.txt  numbers for text, with 95 %
            bootstrap intervals over storms

Extreme event: a MSWEP cell inside the footprint above its P95 (step 04; main
wet threshold 0.25 mm, the notes repeat the key numbers with 1 mm). Domain:
all cells (all) or cells over the land of the selection (land); both versions
are produced. Quadrants: quadrants.main (D016).
Fig. 5: % of the extreme events of each basin and category that fall in each
quadrant and 200-km ring (the 24 sectors of a panel add up to 100 %; the last
ring is >= 1000 km), as the caption of the draft says.
Fig. 6: % of the extreme events of each basin per 100-km bin of distance,
stacked by category (the bars of a panel add up to 100 %); box of the
distances (ring centres, 50 km resolution) with the mean.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from rocloud_rain.config import ROOT, load_config, out_dirs
from rocloud_rain.geometry import QUADRANTS
from rocloud_rain.io import read_flagged_fixes
from rocloud_rain.selection import quadrant_use

BASINS = ["NA", "EP"]
DOMAINS = ["all", "land"]
# angles (degrees, counter-clockwise from east) of each quadrant, as the draft
TEXKEY = {"TD": "TD", "TS": "TS", "H12": "Ha", "H35": "Hb"}  # no digits in TeX
ANGLES = {"ne": (0, 90), "nw": (90, 180), "sw": (180, 270), "se": (270, 360)}


def storm_bootstrap(storm, num, den, n_boot, ci, rng):
    codes, uniq = pd.factorize(storm)
    s_num = np.bincount(codes, weights=num, minlength=len(uniq))
    s_den = np.bincount(codes, weights=den, minlength=len(uniq))
    k = len(uniq)
    counts = rng.multinomial(k, np.full(k, 1.0 / k), size=n_boot)
    with np.errstate(invalid="ignore", divide="ignore"):
        boot = (counts @ s_num) / (counts @ s_den)
    lo, hi = np.nanpercentile(boot, [(100 - ci) / 2, 100 - (100 - ci) / 2])
    return s_num.sum() / s_den.sum(), lo, hi


def weighted_quantiles(values, weights, qs):
    order = np.argsort(values)
    v, w = values[order], weights[order]
    c = np.cumsum(w) / w.sum()
    return [v[np.searchsorted(c, q)] for q in qs]


def colours(levels):
    """RGB (0-255) of each class of the colour bar: Crameri lipari_r, as the draft."""
    try:
        from cmcrameri import cm

        cmap = cm.lipari_r
    except ImportError:  # only for tests without cmcrameri
        import matplotlib as mpl

        cmap = mpl.colormaps["magma_r"]
    n = len(levels) - 1
    return [tuple(int(round(255 * c)) for c in cmap(i / (n - 1))[:3]) for i in range(n)]


def main() -> None:
    cfg = load_config()
    ex, st = cfg["extremes"], cfg["statistics"]
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    dirs = out_dirs(cfg)
    out, notes_dir = dirs["figdata"], dirs["notes"]
    rng = np.random.default_rng(st["seed"])

    z = np.load(data_dir / "interim" / "extremes_rings.npz")
    zr = np.load(data_dir / "interim" / "rain_rings.npz")
    keys = pd.DataFrame({"storm_id": z["storm_id"], "time": pd.to_datetime(z["time"])})
    keys["row"] = np.arange(len(keys))
    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    df = keys.merge(fixes, on=["storm_id", "time"], how="left", validate="1:1")
    rk = pd.DataFrame({"storm_id": zr["storm_id"], "time": pd.to_datetime(zr["time"])})
    rk["rrow"] = np.arange(len(rk))
    df = df.merge(rk, on=["storm_id", "time"], how="left", validate="1:1")
    ok = z["found"] & df["in_sample"].fillna(False).to_numpy(bool)
    df = df[ok].reset_index(drop=True)
    use = quadrant_use(df, cfg["quadrants"]["main"])[:, :, None]

    width = float(z["ring_width_km"])
    n_ring = z["ext_all_main"].shape[2]
    r_mid = (np.arange(n_ring) + 0.5) * width
    ring200 = np.minimum(
        (r_mid // ex["ring_width_km"]).astype(int),
        int(ex["ring_max_km"] // ex["ring_width_km"]),
    )
    n200 = ring200.max() + 1
    cats = list(cfg["categories_kt"])
    ncell = zr["ncell"][df["rrow"].to_numpy()] * use
    notes = []

    for dom in DOMAINS:
        ext = z[f"ext_{dom}_main"][df["row"].to_numpy()] * use
        ext_s = z[f"ext_{dom}_sens"][df["row"].to_numpy()] * use
        notes.append(f"=== domain: {dom}")

        # ---- Fig. 5: sectors -------------------------------------------------
        shares = {}
        for b in BASINS:
            for c in cats:
                sel = (df["basin"].eq(b) & df["category"].eq(c)).to_numpy()
                counts = ext[sel].sum(axis=0)  # (4, n_ring)
                by200 = np.zeros((4, n200))
                for k in range(n200):
                    by200[:, k] = counts[:, ring200 == k].sum(axis=1)
                total = by200.sum()
                shares[(b, c)] = (100 * by200 / total if total else by200, int(total))
        vmax = max(s.max() for s, _ in shares.values())
        step = 2 if vmax <= 24 else 3
        levels = np.arange(0, step * np.ceil(vmax / step) + step / 2, step)
        rgb = colours(levels)
        lines = []
        for (b, c), (s, _total) in shares.items():
            for qi, q in enumerate(QUADRANTS):
                a0, a1 = ANGLES[q]
                for k in range(n200):
                    cls = min(int(s[qi, k] // step), len(rgb) - 1)
                    r, g, bl = rgb[cls]
                    lines.append(
                        f"\\sector{{{b}{TEXKEY[c]}}}{{{a0}}}{{{a1}}}{{{k}}}"
                        f"{{{r},{g},{bl}}}"
                    )
        (out / f"fig05_sectors_{dom}.tex").write_text("\n".join(lines) + "\n", "utf-8")
        lab = [
            f"\\def\\nrings{{{n200}}}",
            f"\\def\\cbstep{{{step:g}}}",
            f"\\def\\cbmax{{{levels[-1]:g}}}",
        ]
        lab += [
            f"\\expandafter\\def\\csname total{b}{TEXKEY[c]}\\endcsname{{{t:,}}}"
            for (b, c), (_, t) in shares.items()
        ]
        lab += [f"\\cbbox{{{i}}}{{{r},{g},{bl}}}" for i, (r, g, bl) in enumerate(rgb)]
        (out / f"fig05_labels_{dom}.tex").write_text("\n".join(lab) + "\n", "utf-8")

        # ---- Fig. 6: histogram and box -------------------------------------
        hb = float(ex["hist_bin_km"])
        box_lines = []
        for b in BASINS:
            in_b = df["basin"].eq(b).to_numpy()
            tot = ext[in_b].sum()
            hist = pd.DataFrame({"r": np.arange(0, r_mid.max() + hb, hb)})
            for c in cats:
                sel = in_b & df["category"].eq(c).to_numpy()
                by_r = ext[sel].sum(axis=(0, 1))
                h = np.bincount(
                    (r_mid // hb).astype(int), weights=by_r, minlength=len(hist)
                )[: len(hist)]
                hist[c] = 100 * h / tot if tot else 0.0
            hist["r"] = hist["r"] + hb / 2
            keep = hist[cats].sum(axis=1).cumsum() <= 99.95
            last = int(np.flatnonzero(keep.to_numpy())[-1]) + 2 if keep.any() else 1
            hist.iloc[:last].to_csv(
                out / f"fig06_hist_{dom}_{b}.csv", index=False, float_format="%.4f"
            )
            w = ext[in_b].sum(axis=(0, 1)).astype(float)
            if w.sum() > 0:
                p5, q1, med, q3, p95 = weighted_quantiles(
                    r_mid, w, [0.05, 0.25, 0.5, 0.75, 0.95]
                )
                mean = float((r_mid * w).sum() / w.sum())
            else:
                p5 = q1 = med = q3 = p95 = mean = 0.0
            box_lines.append(
                f"\\expandafter\\def\\csname box{b}\\endcsname"
                f"{{{p5:g}/{q1:g}/{med:g}/{q3:g}/{p95:g}/{mean:.1f}}}"
            )
            notes.append(
                f"{b}: extreme cells {int(tot)}; distance median {med:.0f} km, mean "
                f"{mean:.0f}, IQR [{q1:.0f}, {q3:.0f}], p5-p95 [{p5:.0f}, {p95:.0f}]"
            )
        r_last = max(
            pd.read_csv(out / f"fig06_hist_{dom}_{b}.csv")["r"].max() for b in BASINS
        )
        xmax = min(int(hb * np.ceil(1.05 * r_last / hb)), int(ex["hist_max_km"]))
        y_top = max(
            pd.read_csv(out / f"fig06_hist_{dom}_{b}.csv")[cats].sum(axis=1).max()
            for b in BASINS
        )
        ymax = 2 * np.ceil(1.08 * y_top / 2)  # same y axis for both basins
        box_lines += [f"\\def\\xmaxH{{{xmax}}}", f"\\def\\ymaxH{{{ymax:g}}}"]
        (out / f"fig06_box_{dom}.tex").write_text("\n".join(box_lines) + "\n", "utf-8")

        # ---- numbers for the text, bootstrap over storms ---------------------
        inner = ring200 == 0
        for b in [*BASINS]:
            for c in ["all", *cats]:
                sel = df["basin"].eq(b).to_numpy().copy()
                if c != "all":
                    sel &= df["category"].eq(c).to_numpy()
                g = df[sel]
                for tag, e in (("0.25 mm", ext[sel]), ("1 mm", ext_s[sel])):
                    num = e[:, :, inner].sum(axis=(1, 2)).astype(float)
                    den = e.sum(axis=(1, 2)).astype(float)
                    if den.sum() == 0:
                        continue
                    r, lo, hi = storm_bootstrap(
                        g["storm_id"],
                        num,
                        den,
                        st["bootstrap_n"],
                        st["ci_percent"],
                        rng,
                    )
                    notes.append(
                        f"  {b} {c:4s} wet {tag:7s} share of extremes within "
                        f"{ex['ring_width_km']} km: {100 * r:5.1f} % "
                        f"[{100 * lo:5.1f}, {100 * hi:5.1f}]"
                    )
            # how often a cell of each 200-km ring is extreme (corrects for area)
            sel = df["basin"].eq(b).to_numpy()
            e_r = ext[sel].sum(axis=(0, 1))
            n_r = ncell[sel].sum(axis=(0, 1))
            frac = [
                100 * e_r[ring200 == k].sum() / max(n_r[ring200 == k].sum(), 1)
                for k in range(n200)
            ]
            notes.append(
                f"  {b} % of footprint cells that are extreme, by 200-km ring: "
                + ", ".join(f"{x:.2f}" for x in frac)
            )
    (notes_dir / "fig05_06_notes.txt").write_text("\n".join(notes) + "\n", "utf-8")
    print("\n".join(notes))


if __name__ == "__main__":
    main()
