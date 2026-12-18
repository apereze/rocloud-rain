"""Figures 8 and 9. Environment of the TCs in R1-R2 (Fig. 8) and R3-R4 (Fig. 9).

    python figures/fig08_09_environment.py

Reads   data/interim/environment_R#.npz and environment_fixes.csv (step 05)
Writes  article/v5/fig08.png, .pdf (R1, R2) and fig09.png, .pdf (R3, R4)
        article/v5/notes/fig08_09_notes.txt

One row per region, as the draft:
(left)  composite SST environment.pre_storm_hours before the fixes in the box
        (shading, deg C) and composite 200-850 hPa shear at the time of the
        fixes (contours, m/s); inset: where the region is.
(right) composite zonal cross section through the centre, +-500 km: specific
        humidity (shading, g/kg) and omega (contours, hPa/h; dashed = ascent).
Every fix weighs the same. Shear on the maps: magnitude of the composite shear
vector mean(V200 - V850). Notes: number of fixes and storms, the means of the
annulus shear (200-800 km) and of the pre-storm SST within 100 km of the
centre, their Spearman correlation with Rp, and the Atlantic against the Pacific
regions, with 95 % intervals resampling storms.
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
    best_corner,
    draw_box,
    fill_nan,
    inset_locator,
    land_on_top,
    panel_title,
    projection,
    setup_map,
    ticks,
)
from rocloud_rain.stats import spearman_storm_ci, storm_mean_ci

FIGURES = {"fig08": ["R1", "R2"], "fig09": ["R3", "R4"]}
SST_LEVELS = np.arange(26.5, 30.51, 0.25)  # centred on 28.5 C: contrast at 29-30 C
Q_LEVELS = np.arange(0.0, 20.01, 1.0)
P_TICKS = [1000, 850, 700, 500, 300, 200, 100]


def colormaps():
    try:
        from cmcrameri import cm

        return cm.vik, cm.davos_r
    except ImportError:  # only for tests without cmcrameri
        return plt.get_cmap("RdBu_r"), plt.get_cmap("YlGnBu")


W_LEVELS = np.array([-40, -35, -30, -25, -20, -15, -10, -5, 2, 4, 6])


def map_shear(d) -> np.ndarray:
    """Magnitude of the composite shear vector (mean magnitude if absent)."""
    if "shear_u" in d:
        return np.hypot(d["shear_u"], d["shear_v"])
    return d["shear_mean"]


def draw_figure(name, regs, data, cfg, out) -> None:
    proj = projection()
    cmap_sst, cmap_q = colormaps()
    plt.rcParams.update(FONT)
    fig = plt.figure(figsize=(17.4 * CM_TO_IN, 14.5 * CM_TO_IN))
    gs = fig.add_gridspec(
        2,
        2,
        width_ratios=[0.82, 1.18],
        hspace=0.28,
        wspace=0.22,
        left=0.055,
        right=0.985,
        top=0.955,
        bottom=0.15,
    )
    buffer = float(cfg["environment"]["map_buffer_deg"])
    names = cfg.get("region_names", {})
    m_sst = m_q = None
    bottom = {}
    for i, reg in enumerate(regs):
        d = data[reg]
        box = cfg["regions"][reg]
        x0, x1, y0, y1 = box
        lon_ext = (x0 - buffer, x1 + buffer)
        lat_ext = (y0 - buffer, y1 + buffer)
        label = f"{reg}, {names[reg]}" if reg in names else reg
        kw = {"projection": proj} if proj is not None else {}
        ax = fig.add_subplot(gs[i, 0], **kw)
        setup_map(ax, proj, lon_ext, lat_ext, ticks(*lon_ext, 5), ticks(*lat_ext, 4))
        tkw = {"transform": proj} if proj is not None else {}
        corner = "lower left"
        if "sst_mean" in d:
            lon, lat = d["map_lon"], d["map_lat"]
            corner = best_corner(d["sst_mean"], lat)
            norm = mcolors.BoundaryNorm(SST_LEVELS, 256, extend="both")
            m_sst = ax.contourf(
                lon,
                lat,
                fill_nan(d["sst_mean"]),  # to the coast; land is drawn on top
                levels=SST_LEVELS,
                cmap=cmap_sst,
                norm=norm,
                extend="both",
                zorder=1,
                **tkw,
            )
            land_on_top(ax, proj)
            sh = map_shear(d)
            lv = np.arange(np.floor(np.nanmin(sh) / 2) * 2, np.nanmax(sh) + 2, 2)
            cs = ax.contour(
                lon, lat, sh, levels=lv, colors="k", linewidths=0.6, zorder=5, **tkw
            )
            ax.clabel(cs, fmt="%d", fontsize=5.5, inline_spacing=2)
        draw_box(ax, box, proj, color="k", lw=1.0, ls="-")
        inset_locator(ax, box, proj, loc=corner)
        panel_title(ax, "ac"[i], label)
        bottom[0] = ax

        ax = fig.add_subplot(gs[i, 1])
        if "q_mean" in d:
            x, p = d["sec_x"], d["sec_levels"]
            m_q = ax.contourf(
                x, p, d["q_mean"], levels=Q_LEVELS, cmap=cmap_q, extend="max"
            )
            w = d["w_mean"]
            neg = W_LEVELS[(W_LEVELS < 0) & (W_LEVELS >= np.nanmin(w) - 5)]
            pos = W_LEVELS[(W_LEVELS > 0) & (W_LEVELS <= np.nanmax(w))]
            for lv, ls in ((neg, "--"), (pos, "-")):
                if lv.size:
                    cs = ax.contour(
                        x, p, w, levels=lv, colors="k", linewidths=0.6, linestyles=ls
                    )
                    ax.clabel(cs, fmt="%d", fontsize=5.5, inline_spacing=2)
            ax.set_ylim(p.max(), max(p.min(), 100))
        else:
            ax.text(
                0.5,
                0.5,
                "cross section not computed",
                ha="center",
                va="center",
                transform=ax.transAxes,
                fontsize=6,
            )
        ax.axvline(0, color="0.3", lw=0.5, ls=":")
        ax.set_yticks(
            [
                t
                for t in P_TICKS
                if "sec_levels" not in d
                or d["sec_levels"].min() <= t <= d["sec_levels"].max()
            ]
        )
        ax.set_xlim(-500, 500)
        ax.set_xticks(np.arange(-400, 401, 200))
        if i == len(regs) - 1:
            ax.set_xlabel("Zonal distance from the centre (km)", fontsize=6.5)
        ax.set_ylabel("Pressure (hPa)", fontsize=6.5, labelpad=1)
        ax.tick_params(labelsize=6, length=2, width=0.5)
        panel_title(ax, "bd"[i], f"{reg}, cross section through the centre")
        bottom[1] = ax

    fig.canvas.draw()
    for mappable, col, label, t in (
        (
            m_sst,
            0,
            "Pre-storm SST (°C); contours: 200-850 hPa shear (m s$^{-1}$)",
            SST_LEVELS[::4],
        ),
        (
            m_q,
            1,
            "q (g kg$^{-1}$); contours: $\\omega$ (hPa h$^{-1}$), dashed: ascent",
            Q_LEVELS[::2],
        ),
    ):
        if mappable is None:
            continue
        pos = bottom[col].get_position()
        cax = fig.add_axes([pos.x0 + 0.05 * pos.width, 0.06, 0.9 * pos.width, 0.016])
        cb = fig.colorbar(mappable, cax=cax, orientation="horizontal", ticks=t)
        cb.set_label(label, fontsize=6.5, labelpad=2)
        cb.ax.tick_params(labelsize=6, length=2, width=0.5)
        cb.outline.set_linewidth(0.5)
    fig.savefig(out / f"{name}.png", dpi=600)
    fig.savefig(out / f"{name}.pdf", dpi=600)
    plt.close(fig)


def notes_for(reg, d, pf, st, rng) -> list[str]:
    g = pf[pf["region"] == reg]
    lines = [f"{reg}: {len(g)} fixes, {g['storm_id'].nunique()} storms"]
    for col, label, unit in (
        ("shear_annulus", "annulus shear 200-800 km", "m/s"),
        ("sst_pre_center", "pre-storm SST within 100 km", "C"),
    ):
        if col in g:
            mean, lo, hi, k = storm_mean_ci(
                g["storm_id"], g[col], st["bootstrap_n"], st["ci_percent"], rng
            )
            lines.append(
                f"  {label}: {mean:.2f} {unit} [{lo:.2f}, {hi:.2f}] ({k} storms); "
                f"median {g[col].median():.2f}"
            )
    for col, label in (("shear_annulus", "shear"), ("sst_pre_center", "SST")):
        if col in g and "r_mean" in g:
            rho, lo, hi, n = spearman_storm_ci(
                g["storm_id"],
                g["r_mean"],
                g[col],
                st["bootstrap_n"],
                st["ci_percent"],
                rng,
            )
            lines.append(
                f"  Spearman rho(Rp, {label}): {rho:+.2f} [{lo:+.2f}, {hi:+.2f}] "
                f"({n} fixes)"
            )
    if "sst_mean" in d:
        sst, sh = d["sst_mean"], map_shear(d)
        lines.append(
            f"  map: SST {np.nanmin(sst):.2f}-{np.nanmax(sst):.2f} C, composite "
            f"shear {np.nanmin(sh):.1f}-{np.nanmax(sh):.1f} m/s (mean magnitude "
            f"{np.nanmin(d['shear_mean']):.1f}-{np.nanmax(d['shear_mean']):.1f}), "
            f"fixes per cell up to {int(d['sst_n'].max())}"
        )
    if "q_mean" in d:
        x, p, w, q = d["sec_x"], d["sec_levels"], d["w_mean"], d["q_mean"]
        k, j = np.unravel_index(np.nanargmin(w), w.shape)
        i700 = int(np.argmin(np.abs(p - 700)))
        lines.append(
            f"  section ({int(d['sec_n'])} fixes): strongest ascent {w[k, j]:.1f} "
            f"hPa/h at {p[k]:.0f} hPa, x = {x[j]:+.0f} km; q at 700 hPa in the "
            f"centre {q[i700, x.size // 2]:.1f} g/kg"
        )
    return lines


def main() -> None:
    cfg = load_config()
    st = cfg["statistics"]
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    dirs = out_dirs(cfg)
    rng = np.random.default_rng(st["seed"])
    data = {}
    for reg in cfg["regions"]:
        path = data_dir / "interim" / f"environment_{reg}.npz"
        data[reg] = dict(np.load(path)) if path.exists() else {}
    pf = pd.read_csv(
        data_dir / "interim" / "environment_fixes.csv", parse_dates=["time"]
    )
    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    pf = pf.merge(
        fixes[["storm_id", "time", "r_mean"]], on=["storm_id", "time"], how="left"
    )
    notes = [
        f"fixes: {cfg['environment']['fixes']}; SST "
        f"{cfg['environment']['pre_storm_hours']} h before the fix; shear and "
        "cross sections at the time of the fix; 95 % intervals resampling storms"
    ]
    for reg in cfg["regions"]:
        notes += notes_for(reg, data[reg], pf, st, rng)
    basin = pf["region"].map({"R1": "Atlantic R1+R2", "R2": "Atlantic R1+R2"})
    pf["group"] = basin.fillna("Pacific R3+R4")
    notes.append("Atlantic against Pacific regions (95 % intervals resampling storms):")
    for col, unit in (
        ("shear_annulus", "m/s"),
        ("sst_pre_center", "C"),
        ("r_mean", "km"),
    ):
        parts = []
        for grp, g in pf.groupby("group"):
            mean, lo, hi, _ = storm_mean_ci(
                g["storm_id"], g[col], st["bootstrap_n"], st["ci_percent"], rng
            )
            parts.append(f"{grp} {mean:.2f} [{lo:.2f}, {hi:.2f}] {unit}")
        notes.append(f"  {col}: " + "; ".join(parts))
    (dirs["notes"] / "fig08_09_notes.txt").write_text("\n".join(notes) + "\n", "utf-8")
    print("\n".join(notes))
    for name, regs in FIGURES.items():
        draw_figure(name, regs, data, cfg, dirs["article"])
        print(f"written {dirs['article'] / name}.png and .pdf")


if __name__ == "__main__":
    main()
