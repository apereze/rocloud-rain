"""Figure 3: seasonal maps of TC rain rate, size and structure metrics.

    python figures/fig03_seasonal_maps.py

Reads   data/interim/rain_season_grid.npz (step 02), data/processed/fixes.csv
Writes  figures/fig03.png and figures/fig03.pdf (map: matplotlib + cartopy with
        the helpers of the draft, rocloud_rain.maps), figures/data/fig03_notes.txt

Rows: May-Jun, Jul-Sep, Oct-Nov. Columns:
  1  6-h mean rain rate (mm h-1) of each 1 degree cell while it is inside the
     footprint of a TC of the sample: sum(P a) / sum(a) / 6 h over the MSWEP
     cells of the 1 degree cell and over the fixes, cloud quadrants only.
  2  mean Rp (r_mean, km) of the fixes centred in the cell, all fixes of the
     sample, as in the draft (exception to D007 decided on 17 Dec, D014).
  3-5 mean A, S, D of the same fixes (fixes without the metric are skipped).
A cell is drawn only when at least map_min_fixes fixes enter it (column 1:
fixes whose footprint covers it; columns 2-5: fixes centred in it).
"""

from __future__ import annotations

import matplotlib as mpl
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

from rocloud_rain.config import ROOT, load_config
from rocloud_rain.io import read_flagged_fixes

LON_EXTENT, LAT_EXTENT = (-130, -60), (5, 35)
CM_TO_IN = 1 / 2.54
COLUMNS = [
    ("rate", "Mean rain rate", "6-h mean rain rate (mm h$^{-1}$)"),
    ("r_mean", "Mean Rp", "Mean Rp (km)"),
    ("asymmetry", "Mean A", None),
    ("solidity", "Mean S", None),
    ("dispersion", "Mean D", "A, S, D (dimensionless)"),
]
# colour ranges fitted to the data (p10-p90 of the cells), arrows beyond
LEVELS = {
    "rate": np.arange(0, 2.01, 0.25),
    "r_mean": np.arange(400, 901, 100),
    "metric": np.arange(0.2, 0.801, 0.05),
}
TICKS = {
    "rate": np.arange(0, 2.01, 0.5),
    "r_mean": np.arange(400, 901, 100),
    "metric": np.arange(0.2, 0.81, 0.1),
}


def colormaps():
    """Crameri colour maps: navia_r and roma_r of the draft; batlow for Rp.

    Rp used vik in the draft, a diverging map whose white centre (600-700 km,
    the most common sizes) cannot be told apart from the empty cells; batlow is
    sequential and has no white.
    """
    try:
        from cmcrameri import cm

        return cm.navia_r, cm.batlow, cm.roma_r
    except ImportError:  # only for tests without cmcrameri
        return (
            mpl.colormaps["YlGnBu"],
            mpl.colormaps["RdBu_r"],
            mpl.colormaps["Spectral"],
        )


def rate_maps(z, edges_lon, edges_lat, min_fixes):
    """Column 1 on the map cells: rate (mm h-1) per season."""
    lat, lon = z["lat"], z["lon"]
    jj = np.digitize(lat, edges_lat) - 1
    ii = np.digitize(lon, edges_lon) - 1
    ny, nx = len(edges_lat) - 1, len(edges_lon) - 1
    ok_j = (jj >= 0) & (jj < ny)
    ok_i = (ii >= 0) & (ii < nx)
    out = []
    for k in range(len(z["seasons"])):
        rain = np.zeros((ny, nx))
        area = np.zeros((ny, nx))
        cover = np.zeros((ny, nx))
        r = z["rain"][k][np.ix_(ok_j, ok_i)]
        a = z["area"][k][np.ix_(ok_j, ok_i)]
        c = z["cover"][k][np.ix_(ok_j, ok_i)]
        rows, cols = np.meshgrid(jj[ok_j], ii[ok_i], indexing="ij")
        np.add.at(rain, (rows, cols), r)
        np.add.at(area, (rows, cols), a)
        np.maximum.at(cover, (rows, cols), c)
        with np.errstate(invalid="ignore", divide="ignore"):
            rate = rain / area / 6.0
        out.append(np.where(cover >= min_fixes, rate, np.nan))
    return out


def fix_maps(df, var, edges_lon, edges_lat, min_fixes):
    """Mean of var of the fixes centred in each map cell (NaN below min_fixes)."""
    df = df[np.isfinite(df[var])]
    s, _, _ = np.histogram2d(
        df["lat"], df["lon"], [edges_lat, edges_lon], weights=df[var]
    )
    n, _, _ = np.histogram2d(df["lat"], df["lon"], [edges_lat, edges_lon])
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n >= min_fixes, s / n, np.nan)


def main() -> None:
    cfg = load_config()
    rc = cfg["rainfall"]
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    out = ROOT / "figures"
    (out / "data").mkdir(parents=True, exist_ok=True)
    step, min_fixes = float(rc["map_bin_deg"]), int(rc["map_min_fixes"])
    edges_lon = np.arange(LON_EXTENT[0], LON_EXTENT[1] + step / 2, step)
    edges_lat = np.arange(LAT_EXTENT[0], LAT_EXTENT[1] + step / 2, step)

    z = np.load(data_dir / "interim" / "rain_season_grid.npz")
    seasons = list(rc["seasons"])
    if list(z["seasons"]) != seasons:
        raise ValueError(f"seasons of step 02 {list(z['seasons'])} != config {seasons}")
    rates = rate_maps(z, edges_lon, edges_lat, min_fixes)

    fixes = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    fixes = fixes[fixes["in_sample"]]
    month = fixes["time"].dt.month

    grids, notes = {}, []
    for k, (name, months) in enumerate(rc["seasons"].items()):
        sub = fixes[month.isin(months)]
        grids[(k, "rate")] = rates[k]
        for var, *_ in COLUMNS[1:]:
            grids[(k, var)] = fix_maps(sub, var, edges_lon, edges_lat, min_fixes)
        stats = ", ".join(
            f"{var} median {np.nanmedian(grids[(k, var)]):.2f} "
            f"[p10 {np.nanpercentile(grids[(k, var)], 10):.2f}, "
            f"p90 {np.nanpercentile(grids[(k, var)], 90):.2f}]"
            for var, *_ in COLUMNS
        )
        notes.append(f"{name}: fixes {len(sub)}; cells: {stats}")
    (out / "data" / "fig03_notes.txt").write_text("\n".join(notes) + "\n", "utf-8")
    print("\n".join(notes))
    draw(grids, seasons, edges_lon, edges_lat, out)


def draw(grids, seasons, edges_lon, edges_lat, out) -> None:
    try:
        import cartopy.crs as ccrs

        from rocloud_rain.maps import configurar_mapa

        proj = ccrs.PlateCarree()
    except ImportError:  # only for tests without cartopy
        proj, configurar_mapa = None, None

    cmap_rate, cmap_rp, cmap_m = colormaps()
    norms = {
        k: mcolors.BoundaryNorm(v, 256, extend="max" if k == "rate" else "both")
        for k, v in LEVELS.items()
    }
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.6}
    )
    # height chosen for maps of aspect 70 x 30 degrees (PlateCarree) in 5 columns
    fig = plt.figure(figsize=(17.4 * CM_TO_IN, 7.0 * CM_TO_IN))
    gs = fig.add_gridspec(
        3, 5, hspace=0.08, wspace=0.05, left=0.07, right=0.99, top=0.93, bottom=0.22
    )
    axes = {}
    meshes = {}
    letters = "abcdefghijklmno"
    for k, season in enumerate(seasons):
        for j, (var, title, _) in enumerate(COLUMNS):
            kw = {"projection": proj} if proj is not None else {}
            ax = fig.add_subplot(gs[k, j], **kw)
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
                    label_size=6,
                    grid_spacing=10,
                    grid_color="0.6",
                    grid_alpha=0.3,
                    land_color="w",
                    lon_tick_spacing=20,
                    lat_tick_spacing=10,
                )
                # longitudes away from the map edges, so that labels of
                # neighbouring maps do not touch
                ax.set_xticks([-120, -100, -80], crs=proj)
            else:
                ax.set_xlim(*LON_EXTENT)
                ax.set_ylim(*LAT_EXTENT)
                ax.set_aspect("equal")  # as PlateCarree
                ax.set_xticks([-120, -100, -80])
            cmap, norm = (
                (cmap_rate, norms["rate"])
                if var == "rate"
                else (
                    (cmap_rp, norms["r_mean"])
                    if var == "r_mean"
                    else (cmap_m, norms["metric"])
                )
            )
            kw = {"transform": proj} if proj is not None else {}
            meshes[var] = ax.pcolormesh(
                edges_lon,
                edges_lat,
                grids[(k, var)],
                cmap=cmap,
                norm=norm,
                shading="flat",
                **kw,
            )
            ax.text(
                0.02,
                0.95,
                f"({letters[k * 5 + j]})",
                transform=ax.transAxes,
                fontsize=6.5,
                fontweight="bold",
                va="top",
                ha="left",
                bbox={"facecolor": "w", "edgecolor": "none", "pad": 0.8},
                zorder=6,
            )
            axes[(k, j)] = ax
            if k == 0:
                ax.set_title(title, fontsize=7, fontweight="bold", pad=3)
            if j == 0:
                ax.text(
                    -0.34,
                    0.5,
                    season.replace("-", "\u2013"),
                    transform=ax.transAxes,
                    rotation=90,
                    va="center",
                    ha="center",
                    fontsize=7,
                    fontweight="bold",
                )
            else:
                ax.set_yticklabels([])
            if k != len(seasons) - 1:
                ax.set_xticklabels([])

    fig.canvas.draw()  # cartopy fixes the map aspect at draw time
    last = len(seasons) - 1
    bottom = min(axes[(last, j)].get_position().y0 for j in range(5))

    def colorbar(cols, mesh, label, ticks):
        pos0 = axes[(last, cols[0])].get_position()
        pos1 = axes[(last, cols[-1])].get_position()
        width = pos1.x1 - pos0.x0
        cax = fig.add_axes(
            [pos0.x0 + 0.04 * width, bottom - 0.125, 0.92 * width, 0.028]
        )
        cb = fig.colorbar(mesh, cax=cax, orientation="horizontal", ticks=ticks)
        cb.set_label(label, fontsize=6.5, labelpad=1)
        cb.ax.tick_params(labelsize=5.5, length=2, width=0.5)
        cb.outline.set_linewidth(0.5)

    colorbar([0], meshes["rate"], COLUMNS[0][2], TICKS["rate"])
    colorbar([1], meshes["r_mean"], COLUMNS[1][2], TICKS["r_mean"])
    colorbar([2, 3, 4], meshes["dispersion"], COLUMNS[4][2], TICKS["metric"])
    fig.savefig(out / "fig03.png", dpi=600)
    fig.savefig(out / "fig03.pdf")
    plt.close(fig)
    print(f"written {out / 'fig03.png'} and fig03.pdf")


if __name__ == "__main__":
    main()
