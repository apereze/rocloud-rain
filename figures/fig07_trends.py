"""Figure 7. Trends of the size and structure of the TCs, and fixes by region.

    python figures/fig07_trends.py

Reads   data/processed/fixes.csv (step 01), config/analysis.yaml (trends, regions)
Writes  article/v5/fig07.png (600 dpi) and fig07.pdf
        build/figdata/fig07_trends.csv     trend, p-value and significance per cell
        build/figdata/fig07_supp.csv       storm-level Rp trends (supplementary
                                           figure, figures/tex/fig07_supp.tex)
        article/v5/notes/fig07_notes.txt   numbers for text and caption

Maps A-D (as the draft): trend per 2-degree cell of the annual mean of Rp, S, A
and D over the fixes in the cell (fixes: trends.fixes, all usable ROCLOUD fixes
by default). A cell needs trends.min_years years with fixes. Trend: OLS slope of
the annual means; local p-value by permutation (the annual means shuffled among
the years, trends.permutation_n times); significance: Benjamini-Hochberg false
discovery rate over the cells of each variable (alpha_FDR 0.10, Wilks 2016),
white crosses. Field significance of each map (Livezey and Chen 1983): number of
cells with local p < trends.field_alpha_local against trends.field_permutations
random orders of the years applied to all cells at once (keeps their spatial
correlation). The draft used a bootstrap of the (year, mean) pairs, which with
3-5 years per cell flags about 15 % of the cells even with the years shuffled.
Bars: number of 6-h fixes by category inside each region box R1-R4.
Supplementary: trend of the storm-mean Rp by basin and by lifetime maximum
category (one value per storm, 95 % interval resampling storms).
Units: Rp km per year; S, A, D 1e-3 per year (they are dimensionless).
"""

from __future__ import annotations

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from rocloud_rain.config import ROOT, load_config, out_dirs
from rocloud_rain.io import read_flagged_fixes
from rocloud_rain.mapstyle import (
    CM_TO_IN,
    FONT,
    colorbar_below,
    panel_title,
    projection,
    setup_map,
    ticks,
)
from rocloud_rain.stats import fdr_bh, field_test, permutation_trend

# variable: (panel title, colour bar label, scale, limit of the colour bar, class width,
# tick spacing). Rp as the draft (+-15 km/yr); S, A, D +-10e-3/yr: the 5-95 %
# range of the cell trends of ROCLOUD 3.0.0 is about +-9e-3/yr, the +-2e-3 of the
# draft saturated almost every cell
VARS = {
    "r_mean": ("Rp", "Rp trend (km yr$^{-1}$)", 1.0, 15.0, 2.5, 5.0),
    "solidity": ("S", "S trend (10$^{-3}$ yr$^{-1}$)", 1e3, 10.0, 1.25, 5.0),
    "asymmetry": ("A", "A trend (10$^{-3}$ yr$^{-1}$)", 1e3, 10.0, 1.25, 5.0),
    "dispersion": ("D", "D trend (10$^{-3}$ yr$^{-1}$)", 1e3, 10.0, 1.25, 5.0),
}
MAP_TITLES = {
    "r_mean": "Mean radius Rp",
    "solidity": "Solidity S",
    "asymmetry": "Asymmetry A",
    "dispersion": "Dispersion D",
}
CAT_LABELS = {"TD": "TD", "TS": "TS", "H12": "H1-2", "H35": "H3-5"}
CAT_COLOURS = {"TD": "#66C2A5", "TS": "#E6F598", "H12": "#FEE08B", "H35": "#F46D43"}
BOX_COLOUR = "#1B7837"


def select(fixes: pd.DataFrame, mode: str) -> pd.DataFrame:
    if mode not in ("usable", "in_sample"):
        raise ValueError(f"trends.fixes must be usable or in_sample, not {mode}")
    return fixes[fixes[mode]].copy()


def cell_trends(df, tr, rng) -> pd.DataFrame:
    """Trend of every variable in every cell with enough years."""
    step = float(tr["cell_deg"])
    lon0, lat0 = tr["lon"][0], tr["lat"][0]
    df = df[
        df["lon"].between(*tr["lon"], inclusive="left")
        & df["lat"].between(*tr["lat"], inclusive="left")
    ].copy()
    df["ix"] = np.floor((df["lon"] - lon0) / step).astype(int)
    df["iy"] = np.floor((df["lat"] - lat0) / step).astype(int)
    df["year"] = df["time"].dt.year
    rows = []
    for var in tr["variables"]:
        scale = VARS[var][2]
        annual = (
            df.dropna(subset=[var]).groupby(["ix", "iy", "year"])[var].mean() * scale
        )
        for (ix, iy), s in annual.groupby(level=[0, 1]):
            years = s.index.get_level_values("year").to_numpy()
            if years.size < int(tr["min_years"]):
                continue
            slope, p, lo, hi = permutation_trend(
                years, s.to_numpy(), int(tr["permutation_n"]), rng
            )
            rows.append(
                {
                    "variable": var,
                    "lon": lon0 + (ix + 0.5) * step,
                    "lat": lat0 + (iy + 0.5) * step,
                    "n_years": years.size,
                    "slope": slope,
                    "p": p,
                    "ci_low": lo,
                    "ci_high": hi,
                }
            )
    out = pd.DataFrame(rows)
    out["sig_local"] = out["p"] < float(tr["alpha_fdr"])
    out["sig_fdr"] = False
    out["p_fdr"] = 0.0
    for _, g in out.groupby("variable"):
        sig, p_fdr = fdr_bh(g["p"].to_numpy(), float(tr["alpha_fdr"]))
        out.loc[g.index, "sig_fdr"] = sig
        out.loc[g.index, "p_fdr"] = p_fdr
    return out


def cell_matrix(df, tr, var) -> tuple[np.ndarray, np.ndarray]:
    """Annual means of var: matrix[cell, year] (NaN = no fix that year)."""
    step = float(tr["cell_deg"])
    d = df[
        df["lon"].between(*tr["lon"], inclusive="left")
        & df["lat"].between(*tr["lat"], inclusive="left")
    ].dropna(subset=[var])
    cell = np.floor((d["lon"] - tr["lon"][0]) / step).astype(int) * 1000 + np.floor(
        (d["lat"] - tr["lat"][0]) / step
    ).astype(int)
    annual = d.groupby([cell.rename("cell"), d["time"].dt.year.rename("year")])[
        var
    ].mean()
    table = annual.unstack("year")
    years = np.arange(table.columns.min(), table.columns.max() + 1)
    return years, table.reindex(columns=years).to_numpy() * VARS[var][2]


def field_significance(df, tr, rng) -> dict[str, tuple[int, float, float, float]]:
    """{var: (cells with local p < alpha, null median, null 95th pct, field p)}."""
    out = {}
    for var in tr["variables"]:
        years, m = cell_matrix(df, tr, var)
        obs, null, pf = field_test(
            years,
            m,
            int(tr["min_years"]),
            float(tr["field_alpha_local"]),
            int(tr["field_permutations"]),
            rng,
        )
        out[var] = (obs, float(np.median(null)), float(np.percentile(null, 95)), pf)
    return out


def storm_trends(df, cats, n_boot, ci, alpha_fdr, rng) -> pd.DataFrame:
    """Trend of the storm-mean Rp (one value per storm) by basin and category.

    Storms are independent, so they are the unit: OLS of the storm means on
    the year of the storm, interval resampling storms, permutation p-value.
    Category: lifetime maximum among the usable fixes.
    """
    order = {c: i for i, c in enumerate(cats)}
    g = df.dropna(subset=["r_mean"]).groupby("storm_id")
    st = pd.DataFrame(
        {
            "year": g["time"].min().dt.year,
            "basin": g["basin"].first(),
            "maxcat": g["category"].agg(lambda c: max(c, key=order.get)),
            "rp": g["r_mean"].mean(),
        }
    )
    rows = []
    for basin in ("NA", "EP"):
        for cat in ["all", *cats]:
            d = st[st["basin"] == basin]
            if cat != "all":
                d = d[d["maxcat"] == cat]
            if len(d) < 10:
                continue
            x, y = d["year"].to_numpy(float), d["rp"].to_numpy()
            slope, p, _, _ = permutation_trend(x, y, 2000, rng)
            idx = rng.integers(0, len(d), (n_boot, len(d)))
            xb, yb = x[idx], y[idx]
            xa = xb - xb.mean(1, keepdims=True)
            boot = (xa * (yb - yb.mean(1, keepdims=True))).sum(1) / (xa**2).sum(1)
            lo, hi = np.percentile(boot, [(100 - ci) / 2, 100 - (100 - ci) / 2])
            rows.append(
                {
                    "basin": basin,
                    "category": cat,
                    "storms": len(d),
                    "mean_rp": y.mean(),
                    "slope": slope,
                    "ci_low": lo,
                    "ci_high": hi,
                    "p": p,
                }
            )
    out = pd.DataFrame(rows)
    out.insert(0, "pos", np.arange(len(out))[::-1] + (out["basin"] == "NA") * 1.0)
    out["sig_fdr"], _ = fdr_bh(out["p"].to_numpy(), alpha_fdr)
    out["label"] = [
        f"{b} {'all' if c == 'all' else CAT_LABELS[c]} ({n})"
        for b, c, n in zip(out["basin"], out["category"], out["storms"], strict=True)
    ]
    return out


def write_supp_ticks(storms: pd.DataFrame, path) -> None:
    """y ticks and labels of figures/tex/fig07_supp.tex."""
    pos = ",".join(f"{p:g}" for p in storms["pos"])
    labels = ",".join("{" + lab + "}" for lab in storms["label"])
    lo = min(storms["ci_low"].min(), -1.0)
    hi = max(storms["ci_high"].max(), 1.0)
    lim = np.ceil(max(-lo, hi) / 2) * 2
    path.write_text(
        f"\\newcommand{{\\suppyticks}}{{{pos}}}\n"
        f"\\newcommand{{\\suppylabels}}{{{labels}}}\n"
        f"\\newcommand{{\\suppxlim}}{{{lim:g}}}\n"
        f"\\newcommand{{\\suppymax}}{{{storms['pos'].max() + 0.6:g}}}\n",
        "utf-8",
    )


def region_counts(df, regions, cats) -> pd.DataFrame:
    rows = []
    for name, (x0, x1, y0, y1) in regions.items():
        inside = df[df["lon"].between(x0, x1) & df["lat"].between(y0, y1)]
        for c in cats:
            sub = inside[inside["category"] == c]
            rows.append(
                {
                    "region": name,
                    "category": c,
                    "fixes": len(sub),
                    "storms": sub["storm_id"].nunique(),
                }
            )
    return pd.DataFrame(rows)


def region_trends(df, regions, tr, rng) -> list[str]:
    """Trend of the annual mean over the fixes inside each region box."""
    lines = []
    df = df.assign(year=df["time"].dt.year)
    for name, (x0, x1, y0, y1) in regions.items():
        inside = df[df["lon"].between(x0, x1) & df["lat"].between(y0, y1)]
        parts = []
        for var in tr["variables"]:
            label, _, scale, *_ = VARS[var]
            s = inside.dropna(subset=[var]).groupby("year")[var].mean() * scale
            slope, p, lo, hi = permutation_trend(
                s.index.to_numpy(), s.to_numpy(), int(tr["permutation_n"]), rng
            )
            parts.append(
                f"{label} {slope:+.2f} [{lo:+.2f}, {hi:+.2f}] p={p:.3f} ({s.size} yr)"
            )
        lines.append(f"  {name}: " + "; ".join(parts))
    return lines


def draw(trends, counts, regions, tr, cats, out, names=None) -> None:
    names = names or {}
    proj = projection()
    plt.rcParams.update(FONT)
    fig = plt.figure(figsize=(17.4 * CM_TO_IN, 14.0 * CM_TO_IN))
    gs = fig.add_gridspec(
        3,
        4,
        height_ratios=[1, 1, 0.78],
        hspace=0.55,
        wspace=0.30,
        left=0.07,
        right=0.985,
        top=0.965,
        bottom=0.05,
    )
    lon, lat = tr["lon"], tr["lat"]
    step = float(tr["cell_deg"])
    edges_lon = np.arange(lon[0], lon[1] + step / 2, step)
    edges_lat = np.arange(lat[0], lat[1] + step / 2, step)
    ny, nx = edges_lat.size - 1, edges_lon.size - 1
    try:
        from cmcrameri import cm

        cmap = cm.vik
    except ImportError:  # only for tests without cmcrameri
        cmap = plt.get_cmap("RdBu_r")

    axes, meshes = [], []
    for k, var in enumerate(tr["variables"]):
        label, cb_label, _, vmax, dv, dt = VARS[var]
        kw = {"projection": proj} if proj is not None else {}
        ax = fig.add_subplot(gs[k // 2, 2 * (k % 2) : 2 * (k % 2) + 2], **kw)
        # inner meridians only: 60 W at the edge would be cut (as Fig. 3)
        setup_map(
            ax,
            proj,
            lon,
            lat,
            ticks(lon[0] + 1, lon[1] - 1, 20),
            ticks(lat[0], lat[1], 10),
        )
        g = trends[trends["variable"] == var]
        grid = np.full((ny, nx), np.nan)
        ix = np.round((g["lon"].to_numpy() - lon[0]) / step - 0.5).astype(int)
        iy = np.round((g["lat"].to_numpy() - lat[0]) / step - 0.5).astype(int)
        grid[iy, ix] = g["slope"].to_numpy()
        levels = np.arange(-vmax, vmax + dv / 2, dv)
        norm = mcolors.BoundaryNorm(levels, 256, extend="both")
        kw = {"transform": proj} if proj is not None else {}
        mesh = ax.pcolormesh(
            edges_lon, edges_lat, grid, cmap=cmap, norm=norm, rasterized=True, **kw
        )
        sig = g[g["sig_fdr"]]
        ax.plot(
            sig["lon"],
            sig["lat"],
            "x",
            color="w",
            ms=2.6,
            mew=0.7,
            ls="none",
            zorder=6,
            **kw,
        )
        if k == 0:
            for name, (x0, x1, y0, y1) in regions.items():
                ax.plot(
                    [x0, x1, x1, x0, x0],
                    [y0, y0, y1, y1, y0],
                    color=BOX_COLOUR,
                    lw=0.9,
                    ls="--",
                    zorder=7,
                    **kw,
                )
                # label above the box, or below when another box is there
                above = not any(  # label ~2.5 x 1.6 degrees
                    b[0] < x0 + 2.5
                    and x0 - 0.5 < b[1]
                    and b[2] < y1 + 2.0
                    and y1 < b[3]
                    for n, b in regions.items()
                    if n != name
                )
                ax.text(
                    x0 if above else 0.5 * (x0 + x1),
                    y1 + 0.4 if above else y0 - 0.4,
                    name,
                    color=BOX_COLOUR,
                    fontsize=6,
                    fontweight="bold",
                    ha="left" if above else "center",
                    va="bottom" if above else "top",
                    zorder=8,
                    **kw,
                )
        panel_title(ax, "abcd"[k], MAP_TITLES[var])
        axes.append(ax)
        meshes.append((mesh, cb_label, np.arange(-vmax, vmax + dt / 2, dt)))

    ymax = counts["fixes"].max()
    ytop = max(10, np.ceil(1.15 * ymax / 10) * 10)
    for j, name in enumerate(regions):
        ax = fig.add_subplot(gs[2, j])
        c = counts[counts["region"] == name].set_index("category").loc[cats]
        x = np.arange(len(cats))
        ax.bar(
            x,
            c["fixes"],
            color=[CAT_COLOURS[k] for k in cats],
            edgecolor="0.3",
            linewidth=0.4,
            width=0.72,
        )
        for xi, v in zip(x, c["fixes"], strict=True):
            ax.text(xi, v + 0.02 * ytop, f"{v}", ha="center", va="bottom", fontsize=5.5)
        ax.set_xticks(x, [CAT_LABELS[k] for k in cats], fontsize=6)
        ax.set_ylim(0, ytop)
        panel_title(
            ax, "efgh"[j], f"{name}, {names[name]}" if name in names else name, 6.3
        )
        ax.tick_params(labelsize=6, length=2, width=0.5)
        ax.grid(axis="y", color="0.85", lw=0.4)
        ax.set_axisbelow(True)
        if j == 0:
            ax.set_ylabel("6-h fixes", fontsize=6.5)

    fig.canvas.draw()
    for ax, (mesh, label, t) in zip(axes, meshes, strict=True):
        colorbar_below(fig, ax, mesh, label, ticks=t, dy=0.05, h=0.013)
    fig.savefig(out / "fig07.png", dpi=600)
    fig.savefig(out / "fig07.pdf", dpi=600)
    plt.close(fig)


def main() -> None:
    cfg = load_config()
    tr, regions = cfg["trends"], cfg["regions"]
    cats = list(cfg["categories_kt"])
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    dirs = out_dirs(cfg)
    rng = np.random.default_rng(cfg["statistics"]["seed"])

    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    df = select(fixes, tr["fixes"])
    trends = cell_trends(df, tr, rng)
    trends.to_csv(
        dirs["figdata"] / "fig07_trends.csv", index=False, float_format="%.6g"
    )
    counts = region_counts(df, regions, cats)

    y0, y1 = df["time"].dt.year.min(), df["time"].dt.year.max()
    notes = [
        f"fixes: {tr['fixes']} ({len(df)} fixes, {df['storm_id'].nunique()} storms, "
        f"{y0}-{y1}); cells of {tr['cell_deg']:g} deg with >= {tr['min_years']} "
        f"years; permutation test {tr['permutation_n']}; FDR alpha {tr['alpha_fdr']}"
    ]
    for var, g in trends.groupby("variable", sort=False):
        label, _, scale, *_ = VARS[var]
        unit = "km/yr" if scale == 1 else "1e-3/yr"
        s = g[g["sig_fdr"]]
        chance = tr["alpha_fdr"] * len(g)
        notes.append(
            f"{label}: cells {len(g)}; local p < {tr['alpha_fdr']}: "
            f"{g['sig_local'].sum()} (expected by chance ~{chance:.0f}); "
            f"FDR significant {len(s)} (p_FDR {g['p_fdr'].iloc[0]:.4f}): "
            f"{(s['slope'] > 0).sum()} positive, {(s['slope'] < 0).sum()} negative; "
            f"median trend {g['slope'].median():+.2f} {unit}"
        )
    notes.append(
        f"field significance (Livezey and Chen 1983; local p < "
        f"{tr['field_alpha_local']}, {tr['field_permutations']} permutations of "
        "the years):"
    )
    for var, (obs, med, p95, pf) in field_significance(df, tr, rng).items():
        notes.append(
            f"  {VARS[var][0]}: {obs} cells; random years median {med:.0f}, 95th "
            f"percentile {p95:.0f}; field p = {pf:.3f}"
        )
    st = cfg["statistics"]
    storms = storm_trends(
        df,
        cats,
        int(st["bootstrap_n"]),
        float(st["ci_percent"]),
        float(tr["alpha_fdr"]),
        rng,
    )
    storms.to_csv(dirs["figdata"] / "fig07_supp.csv", index=False, float_format="%.6g")
    write_supp_ticks(storms, dirs["figdata"] / "fig07_supp_ticks.tex")
    span = y1 - y0
    notes.append(
        "storm-mean Rp trend (km/yr, 95 % CI resampling storms, permutation p); "
        f"largest increase compatible with the data over {span} years:"
    )
    for r in storms.itertuples():
        notes.append(
            f"  {r.basin} {r.category}: {r.slope:+.2f} "
            f"[{r.ci_low:+.2f}, {r.ci_high:+.2f}] p={r.p:.3f} ({r.storms} storms); "
            f"up to {r.ci_high * span:+.0f} km = "
            f"{100 * r.ci_high * span / r.mean_rp:+.0f} % of {r.mean_rp:.0f} km"
            + ("; FDR significant" if r.sig_fdr else "")
        )
    notes.append(
        "trend of the annual mean inside each region (95 % t interval, permutation p):"
    )
    notes += region_trends(df, regions, tr, rng)
    notes.append("fixes (storms) by category inside each region:")
    for name, g in counts.groupby("region", sort=False):
        notes.append(
            f"  {name}: "
            + ", ".join(f"{r.category} {r.fixes} ({r.storms})" for r in g.itertuples())
        )
    if tr["fixes"] == "usable" and "in_sample" in fixes:
        alt = cell_trends(select(fixes, "in_sample"), tr, rng)
        notes.append(
            "sensitivity, only the storms that touch land (in_sample): "
            + "; ".join(
                f"{VARS[v][0]} cells {len(g)}, FDR significant {g['sig_fdr'].sum()}"
                for v, g in alt.groupby("variable", sort=False)
            )
        )
    (dirs["notes"] / "fig07_notes.txt").write_text("\n".join(notes) + "\n", "utf-8")
    print("\n".join(notes))
    draw(trends, counts, regions, tr, cats, dirs["article"], cfg.get("region_names"))
    print(f"written {dirs['article'] / 'fig07.png'} and fig07.pdf")


if __name__ == "__main__":
    main()
