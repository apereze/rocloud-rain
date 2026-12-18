"""Common map style of the figures, on top of the helpers of the draft.

`setup_map` calls `rocloud_rain.maps.configurar_mapa` (funciones_ape.py of the
draft) with the sizes used since Fig. 3, so every map of the article has the
same coastlines, ticks and grid. Without cartopy (tests) it returns a plain
axis with the same limits.
"""

from __future__ import annotations

import numpy as np

CM_TO_IN = 1 / 2.54
FONT = {"font.family": "DejaVu Sans", "font.size": 7, "axes.linewidth": 0.6}


def projection():
    try:
        import cartopy.crs as ccrs

        return ccrs.PlateCarree()
    except ImportError:  # only for tests without cartopy
        return None


def setup_map(ax, proj, lon, lat, xticks, yticks, label_size=6.5) -> None:
    """Coastlines, borders, grid and ticks of a map panel (lon, lat: extents)."""
    if proj is None:
        ax.set_xlim(*lon)
        ax.set_ylim(*lat)
        ax.set_aspect("equal")
        ax.set_xticks(xticks)
        ax.set_yticks(yticks)
        ax.tick_params(labelsize=label_size)
        return
    from rocloud_rain.maps import configurar_mapa

    configurar_mapa(
        ax,
        crs=proj,
        lon_extent=tuple(lon),
        lat_extent=(lat[0], lat[1] + 0.01),
        lon_extent_begin=0,
        lat_extent_begin=0,
        linewidth=0.4,
        tick_width=0.6,
        tick_size=2,
        label_size=label_size,
        grid_spacing=max(1, int(np.diff(xticks[:2])[0]) if len(xticks) > 1 else 5),
        grid_color="0.6",
        grid_alpha=0.0,  # its grid starts at the map edge; ours below, at the ticks
        land_color="0.85",
        lon_tick_spacing=10,
        lat_tick_spacing=5,
    )
    ax.set_xticks(xticks, crs=proj)
    ax.set_yticks(yticks, crs=proj)
    ax.gridlines(
        draw_labels=False,
        xlocs=xticks,
        ylocs=yticks,
        linewidth=0.5,
        color="0.6",
        alpha=0.5,
        linestyle="--",
        zorder=6,
    )


def ticks(lo: float, hi: float, step: float) -> list[float]:
    """Ticks every step inside [lo, hi]."""
    first = np.ceil(lo / step) * step
    return list(np.arange(first, hi + 1e-9, step))


def panel_title(ax, letter: str, text: str = "", fontsize: float = 7) -> None:
    """Title "(a) text" with the letter in bold, as Figs. 1-6 and the P95 map.

    Lower-case letters in parentheses, without boxes, as is usual in the
    International Journal of Climatology (Wiley, RMetS).
    """
    label = rf"$\mathbf{{({letter})}}$"
    ax.set_title(f"{label} {text}".strip(), fontsize=fontsize, pad=3)


def panel_letter(ax, letter: str) -> None:
    """Bold "(a)" inside the upper left of a panel without title (no box)."""
    import matplotlib.patheffects as pe

    ax.text(
        0.02,
        0.97,
        f"({letter})",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7,
        fontweight="bold",
        zorder=10,
        path_effects=[pe.withStroke(linewidth=1.5, foreground="w")],
    )


def colorbar_below(fig, ax, mappable, label, ticks=None, dy=0.06, h=0.018):
    """Horizontal colour bar under a panel (after fig.canvas.draw())."""
    pos = ax.get_position()
    cax = fig.add_axes([pos.x0 + 0.1 * pos.width, pos.y0 - dy, 0.8 * pos.width, h])
    cb = fig.colorbar(mappable, cax=cax, orientation="horizontal", ticks=ticks)
    cb.set_label(label, fontsize=6.5, labelpad=1)
    cb.ax.tick_params(labelsize=6, length=2, width=0.5)
    cb.outline.set_linewidth(0.5)
    return cb


def draw_box(ax, box, proj, color="#1B7837", lw=0.9, ls="--", label=None) -> None:
    """Outline of a region box [lon0, lon1, lat0, lat1]."""
    x0, x1, y0, y1 = box
    kw = {"transform": proj} if proj is not None else {}
    ax.plot(
        [x0, x1, x1, x0, x0],
        [y0, y0, y1, y1, y0],
        color=color,
        lw=lw,
        ls=ls,
        zorder=7,
        **kw,
    )
    if label:
        ax.text(
            x0,
            y1 + 0.4,
            label,
            color=color,
            fontsize=6,
            fontweight="bold",
            ha="left",
            va="bottom",
            zorder=8,
            **kw,
        )


CORNERS = {
    "lower left": (slice(0, None), slice(0, None)),
    "lower right": (slice(0, None), slice(None, None, -1)),
    "upper left": (slice(None, None, -1), slice(0, None)),
    "upper right": (slice(None, None, -1), slice(None, None, -1)),
}


def best_corner(field, lat, size: float = 0.32) -> str:
    """Corner of a map panel that hides the fewest data values (land, NaN, is free).

    field[lat, lon] with lat ascending or descending; the inset takes about
    size x size of the panel. Ties go to the lower left, as the draft.
    """
    f = np.asarray(field)
    if lat[0] > lat[-1]:  # make row 0 the south
        f = f[::-1]
    ny, nx = f.shape
    ky, kx = max(1, int(round(size * ny))), max(1, int(round(size * nx)))
    best, best_n = "lower left", None
    for name, (rs, cs) in CORNERS.items():
        n = int(np.isfinite(f[rs, cs][:ky, :kx]).sum())
        if best_n is None or n < best_n:
            best, best_n = name, n
    return best


def fill_nan(field, n_iter: int = 3) -> np.ndarray:
    """Extend a field into the NaN cells next to it (mean of the valid neighbours).

    Only for drawing: contourf then reaches the coastline, and the land drawn
    on top hides the extended values (land_on_top).
    """
    f = np.array(field, dtype=float)
    for _ in range(n_iter):
        nan = ~np.isfinite(f)
        if not nan.any():
            break
        pad = np.pad(f, 1, constant_values=np.nan)
        neigh = np.stack(
            [
                pad[1 + dy : pad.shape[0] - 1 + dy, 1 + dx : pad.shape[1] - 1 + dx]
                for dy in (-1, 0, 1)
                for dx in (-1, 0, 1)
                if dy or dx
            ]
        )
        with np.errstate(invalid="ignore"):
            import warnings

            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                mean = np.nanmean(neigh, axis=0)
        f[nan] = mean[nan]
    return f


def land_on_top(ax, proj, borders: bool = True) -> None:
    """Grey land, coastline and borders above the shading of the ocean."""
    if proj is None:
        return
    import cartopy.feature as cfeature

    ax.add_feature(cfeature.LAND, facecolor="0.85", edgecolor="none", zorder=3)
    ax.add_feature(cfeature.COASTLINE, linewidth=0.5, zorder=4)
    if borders:
        ax.add_feature(cfeature.BORDERS, linewidth=0.3, zorder=4)


def inset_locator(ax, box, proj, extent=(-130, -60, 5, 35), loc="lower left") -> None:
    """Small map of the domain with the region in red (draft), in corner loc."""
    if proj is None:
        return
    anchor = {
        "lower left": (0.01, 0.01),
        "lower right": (-0.01, 0.01),
        "upper left": (0.01, -0.01),
        "upper right": (-0.01, -0.01),
    }[loc]
    import cartopy.feature as cfeature
    from cartopy.mpl.geoaxes import GeoAxes
    from mpl_toolkits.axes_grid1.inset_locator import inset_axes

    ins = inset_axes(
        ax,
        width="30%",
        height="30%",
        loc=loc,
        bbox_to_anchor=(*anchor, 1, 1),
        bbox_transform=ax.transAxes,
        axes_class=GeoAxes,
        axes_kwargs={"projection": proj},
    )
    ins.set_extent(extent, crs=proj)
    ins.add_feature(cfeature.LAND, facecolor="0.85", lw=0)
    ins.add_feature(cfeature.COASTLINE, linewidth=0.25)
    ins.add_feature(cfeature.BORDERS, linewidth=0.15)
    draw_box(ins, box, proj, color="#C62828", lw=0.7, ls="-")
    ins.spines["geo"].set_linewidth(0.4)
    ins.set_zorder(20)
