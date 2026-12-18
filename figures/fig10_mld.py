"""Figure 10. Pre-storm mixed layer depth anomaly of the TCs in R1-R4.

    python figures/fig10_mld.py
    python figures/fig10_mld.py --pre-hours 0   # sensitivity of step 06, to extra/

Reads   data/interim/mld_R#.npz and mld_fixes.csv (step 06)
Writes  article/v5/fig10.png (600 dpi) and fig10.pdf
        article/v5/notes/fig10_notes.txt

Composite anomaly of the GLORYS12V1 mixed layer depth environment.pre_storm_hours
before the fixes in each box (all usable fixes), with respect to the monthly
climatology 1998-2024 (step 06). Positive: deeper mixed layer than usual. As the
draft: one map per region (box + environment.map_buffer_deg), Crameri vik,
-6 to 6 m. Notes: mean anomaly in the box with a 95 % interval resampling
storms, and the share of fixes with a positive anomaly.
"""

from __future__ import annotations

import argparse

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from rocloud_rain.config import ROOT, load_config, out_dirs
from rocloud_rain.mapstyle import (
    CM_TO_IN,
    FONT,
    draw_box,
    inset_locator,
    panel_letter,
    projection,
    setup_map,
    ticks,
)
from rocloud_rain.stats import storm_mean_ci

LEVELS = np.arange(-6.0, 6.01, 1.0)


def draw(data, cfg, out, name="fig10", label="Pre-storm MLD anomaly (m)") -> None:
    proj = projection()
    try:
        from cmcrameri import cm

        cmap = cm.vik
    except ImportError:  # only for tests without cmcrameri
        cmap = plt.get_cmap("RdBu_r")
    plt.rcParams.update(FONT)
    fig = plt.figure(figsize=(17.4 * CM_TO_IN, 12.0 * CM_TO_IN))
    gs = fig.add_gridspec(
        2, 2, hspace=0.25, wspace=0.12, left=0.06, right=0.985, top=0.95, bottom=0.14
    )
    norm = mcolors.BoundaryNorm(LEVELS, 256, extend="both")
    mesh = None
    axes = []
    for k, (reg, d) in enumerate(data.items()):
        kw = {"projection": proj} if proj is not None else {}
        ax = fig.add_subplot(gs[k // 2, k % 2], **kw)
        lon_ext = (float(d["lon"].min()), float(d["lon"].max()))
        lat_ext = (float(d["lat"].min()), float(d["lat"].max()))
        setup_map(ax, proj, lon_ext, lat_ext, ticks(*lon_ext, 5), ticks(*lat_ext, 3))
        tkw = {"transform": proj} if proj is not None else {}
        mesh = ax.contourf(
            d["lon"],
            d["lat"],
            d["anom"],
            levels=LEVELS,
            cmap=cmap,
            norm=norm,
            extend="both",
            **tkw,
        )
        draw_box(ax, d["box"], proj, color="k", lw=0.8, ls="-")
        inset_locator(ax, d["box"], proj)
        name = cfg.get("region_names", {}).get(reg, "")
        ax.set_title(
            f"{reg}, {name}" if name else reg, fontsize=7.5, fontweight="bold", pad=3
        )
        panel_letter(ax, "ABCD"[k])
        axes.append(ax)
    fig.canvas.draw()
    left, right = axes[-2].get_position(), axes[-1].get_position()
    cax = fig.add_axes(
        [left.x0 + 0.15 * (right.x1 - left.x0), 0.06, 0.7 * (right.x1 - left.x0), 0.02]
    )
    cb = fig.colorbar(mesh, cax=cax, orientation="horizontal", ticks=LEVELS[::2])
    cb.set_label(label, fontsize=6.5, labelpad=1)
    cb.ax.tick_params(labelsize=6, length=2, width=0.5)
    cb.outline.set_linewidth(0.5)
    fig.savefig(out / f"{name}.png", dpi=600)
    fig.savefig(out / f"{name}.pdf", dpi=600)
    plt.close(fig)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pre-hours", type=float, default=None)
    args = ap.parse_args(argv)
    cfg = load_config()
    st, env = cfg["statistics"], cfg["environment"]
    default = float(env["pre_storm_hours"])
    hours = default if args.pre_hours is None else args.pre_hours
    suffix = "" if hours == default else f"_pre{hours:g}h"
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    dirs = out_dirs(cfg)
    rng = np.random.default_rng(st["seed"])
    data = {
        reg: dict(np.load(data_dir / "interim" / f"mld{suffix}_{reg}.npz"))
        for reg in cfg["regions"]
    }
    pf = pd.read_csv(data_dir / "interim" / f"mld_fixes{suffix}.csv")
    notes = [
        f"MLD {hours:g} h before the fix, anomaly to the monthly "
        f"climatology {env['mld_years'][0]}-{env['mld_years'][1]}; fixes: "
        f"{env['fixes']}; 95 % intervals resampling storms"
    ]
    for reg, d in data.items():
        g = pf[pf["region"] == reg]
        mean, lo, hi, k = storm_mean_ci(
            g["storm_id"], g["mld_anom_box"], st["bootstrap_n"], st["ci_percent"], rng
        )
        x0, x1, y0, y1 = d["box"]
        in_box = np.outer(
            (d["lat"] >= y0) & (d["lat"] <= y1), (d["lon"] >= x0) & (d["lon"] <= x1)
        )
        positive = 100 * (g["mld_anom_box"] > 0).mean()
        notes.append(
            f"{reg}: {len(g)} fixes, {k} storms; anomaly in the box {mean:+.2f} m "
            f"[{lo:+.2f}, {hi:+.2f}]; positive in {positive:.0f} % of the fixes; "
            f"climatological MLD in the box {np.nanmean(d['clim_mean'][in_box]):.1f} m;"
            f" map {np.nanmin(d['anom']):+.1f} to {np.nanmax(d['anom']):+.1f} m"
        )
    name = f"fig10{suffix}"
    (dirs["notes"] / f"{name}_notes.txt").write_text("\n".join(notes) + "\n", "utf-8")
    print("\n".join(notes))
    out = dirs["article"] if not suffix else dirs["extra"]
    label = "Pre-storm MLD anomaly (m)" if hours > 0 else "MLD anomaly at the fix (m)"
    draw(data, cfg, out, name, label)
    print(f"written {out / name}.png and .pdf")


if __name__ == "__main__":
    main()
