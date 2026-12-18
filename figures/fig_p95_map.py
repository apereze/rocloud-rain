"""Map of the extreme-rain threshold (P95) and of the extreme events of the TCs.

    python figures/fig_p95_map.py

Reads   data/processed/mswep_6h_p95.nc (step 03), data/interim/extremes_grid.npz
        (step 04), data/interim/land_mask_mswep.npz (step 02)
Writes  figures/fig_p95.png (600 dpi) and figures/fig_p95.pdf, and
        figures/data/fig_p95_notes.txt (numbers for the text)

(a) P95 of the wet 6-h windows of each MSWEP cell (wet >= 0.25 mm), May-November
    1998-2025, in mm per 6 h.
(b) Number of extreme events of the TCs of the sample in each cell: times when
    the cell was inside a footprint (all quadrants, D016) and above its P95.
Maps with the helpers of the draft (rocloud_rain.maps.configurar_mapa) and its
colour maps (Crameri navia_r and buda_r), as the P95 figure of the draft.
The notes add the share of all the P95 exceedances of a cell that occur under a
TC footprint (exceedances expected: 5 % of the wet windows of the cell).
"""

from __future__ import annotations

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

from rocloud_rain.config import ROOT, load_config

LON_EXTENT, LAT_EXTENT = (-130, -60), (5, 35)
CM_TO_IN = 1 / 2.54


def colormaps():
    try:
        from cmcrameri import cm

        return cm.navia_r, cm.buda_r
    except ImportError:  # only for tests without cmcrameri
        import matplotlib as mpl

        return mpl.colormaps["YlGnBu"], mpl.colormaps["magma_r"]


def nice_step(vmax: float, n: int = 10) -> float:
    raw = vmax / n
    p = 10 ** np.floor(np.log10(raw))
    for m in (1, 2, 2.5, 5, 10):
        if m * p >= raw:
            return m * p
    return 10 * p


def draw(lat, lon, p95, count, out) -> None:
    try:
        import cartopy.crs as ccrs

        from rocloud_rain.maps import configurar_mapa

        proj = ccrs.PlateCarree()
    except ImportError:  # only for tests without cartopy
        proj, configurar_mapa = None, None

    cmap_p, cmap_n = colormaps()
    lev_p = np.arange(0, 50.1, 5)
    top = np.nanpercentile(count[count > 0], 99) if (count > 0).any() else 10
    step = nice_step(top)
    lev_n = np.arange(0, step * np.ceil(top / step) + step / 2, step)
    panels = [
        ("(a)", "P95 of the wet 6-h windows", p95, cmap_p, lev_p, "P95 (mm per 6 h)"),
        (
            "(b)",
            "Extreme events of the TCs",
            np.where(count > 0, count, np.nan),
            cmap_n,
            lev_n,
            "Number of extreme 6-h events, 1998-2025",
        ),
    ]
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.6}
    )
    fig = plt.figure(figsize=(17.4 * CM_TO_IN, 5.6 * CM_TO_IN))
    gs = fig.add_gridspec(
        1, 2, wspace=0.08, left=0.05, right=0.99, top=0.92, bottom=0.27
    )
    dlat, dlon = np.median(np.diff(lat)), np.median(np.diff(lon))
    edges_lat = np.append(lat - dlat / 2, lat[-1] + dlat / 2)
    edges_lon = np.append(lon - dlon / 2, lon[-1] + dlon / 2)
    for j, (letter, title, field, cmap, levels, label) in enumerate(panels):
        kw = {"projection": proj} if proj is not None else {}
        ax = fig.add_subplot(gs[0, j], **kw)
        if configurar_mapa is not None:
            configurar_mapa(
                ax,
                crs=proj,
                lon_extent=LON_EXTENT,
                lat_extent=(5, 35.1),
                lat_extent_begin=0,
                linewidth=0.4,
                tick_width=0.6,
                tick_size=2,
                label_size=6.5,
                grid_spacing=10,
                grid_color="0.6",
                grid_alpha=0.3,
                land_color="w",
                lon_tick_spacing=20,
                lat_tick_spacing=10,
            )
            ax.set_xticks([-120, -100, -80], crs=proj)
        else:
            ax.set_xlim(*LON_EXTENT)
            ax.set_ylim(*LAT_EXTENT)
            ax.set_aspect("equal")
        norm = mcolors.BoundaryNorm(levels, 256, extend="max")
        kw = {"transform": proj} if proj is not None else {}
        mesh = ax.pcolormesh(
            edges_lon,
            edges_lat,
            field,
            cmap=cmap,
            norm=norm,
            shading="flat",
            rasterized=True,
            **kw,
        )
        ax.set_title(f"{letter} {title}", fontsize=7.5, fontweight="bold", pad=3)
        if j:
            ax.set_yticklabels([])
        fig.canvas.draw()
        pos = ax.get_position()
        cax = fig.add_axes(
            [pos.x0 + 0.08 * pos.width, pos.y0 - 0.17, 0.84 * pos.width, 0.035]
        )
        ticks = levels[:: max(1, len(levels) // 6)]
        cb = fig.colorbar(mesh, cax=cax, orientation="horizontal", ticks=ticks)
        cb.set_label(label, fontsize=6.5, labelpad=1)
        cb.ax.tick_params(labelsize=6, length=2, width=0.5)
        cb.outline.set_linewidth(0.5)
    fig.savefig(out / "fig_p95.png", dpi=600)
    fig.savefig(out / "fig_p95.pdf", dpi=600)
    plt.close(fig)


def main() -> None:
    import xarray as xr

    cfg = load_config()
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    out = ROOT / "figures"
    (out / "data").mkdir(parents=True, exist_ok=True)

    with xr.open_dataset(data_dir / "processed" / "mswep_6h_p95.nc") as ds:
        lat, lon = ds["lat"].values, ds["lon"].values
        p95 = ds["p95_wet"].values  # (wet, lat, lon): 0.25 mm, 1 mm
        n_wet = ds["n_wet"].values
    g = np.load(data_dir / "interim" / "extremes_grid.npz")
    count = g["count_main"].astype(float)
    land = np.load(data_dir / "interim" / "land_mask_mswep.npz")["land"]

    q = float(cfg["extremes"]["percentile"])
    with np.errstate(invalid="ignore", divide="ignore"):
        share = 100 * count / ((1 - q / 100) * n_wet[0])
    notes = []
    for name, sel in (("domain", np.isfinite(p95[0])), ("land", land)):
        v = p95[0][sel & np.isfinite(p95[0])]
        v1 = p95[1][sel & np.isfinite(p95[1])]
        s = share[sel & np.isfinite(share)]
        notes.append(
            f"{name}: P95 (wet >= 0.25 mm) median {np.median(v):.1f} mm/6h, "
            f"p10-p90 [{np.percentile(v, 10):.1f}, {np.percentile(v, 90):.1f}]; "
            f"wet >= 1 mm median {np.median(v1):.1f}; % of cells > 30 mm/6h "
            f"{100 * np.mean(v > 30):.1f}"
        )
        notes.append(
            f"  {name}: share of the P95 exceedances under a TC footprint: median "
            f"{np.median(s):.1f} %, p90 {np.percentile(s, 90):.1f} %; TC extreme "
            f"events per cell median {np.median(count[sel]):.0f}, max "
            f"{count[sel].max():.0f}"
        )
    (out / "data" / "fig_p95_notes.txt").write_text("\n".join(notes) + "\n", "utf-8")
    print("\n".join(notes))
    draw(lat, lon, p95[0], count, out)
    print(f"written {out / 'fig_p95.png'} and fig_p95.pdf")


if __name__ == "__main__":
    main()
