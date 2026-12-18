"""Diagnostic of the straight lines and blocks of the P95 map (not a paper figure).

    python scripts/diag_p95.py

Reads   data/processed/mswep_6h_p95.nc (step 03)
Writes  figures/diag/diag_p95.png and prints the rows and columns with the
        largest jumps between neighbouring cells.

Two questions: (1) do the lines come from step 03 (they would sit on the borders
of the bands of rows read together, band_rows) or from MSWEP itself; (2) do they
come from the wet-window count (drizzle detection, worst with 0.25 mm) or from
the heavy rain (they would remain with 1 mm).
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from rocloud_rain.config import ROOT, load_config


def jumps(field: np.ndarray, axis: int) -> np.ndarray:
    """|median difference| between neighbouring rows (axis 0) or columns.

    A border of a block shifts the whole line one way, so its median difference
    stays far from zero; the noise of the field averages out.
    """
    return np.abs(np.nanmedian(np.diff(field, axis=axis), axis=1 - axis))


def main() -> None:
    cfg = load_config()
    rows = int(cfg["extremes"]["band_rows"])
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    with xr.open_dataset(data_dir / "processed" / "mswep_6h_p95.nc") as ds:
        lat, lon = ds["lat"].values, ds["lon"].values
        p95 = ds["p95_wet"].values
        n_wet = ds["n_wet"].values.astype(float)
        n_valid = ds["n_valid"].values.astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        fwet = 100 * n_wet / n_valid
    ny = lat.size

    fields = [
        ("P95, wet >= 0.25 mm (mm per 6 h)", p95[0], (0, 50)),
        ("P95, wet >= 1 mm (mm per 6 h)", p95[1], (0, 50)),
        ("Wet windows >= 0.25 mm (%)", fwet[0], (0, 60)),
        ("Wet windows >= 1 mm (%)", fwet[1], (0, 40)),
    ]
    for name, f, _ in fields:
        jr, jc = jumps(f, 0), jumps(f, 1)
        print(name)
        top_r = np.argsort(jr)[::-1][:6]
        # row j of the file order (step 03 flips to ascending lat at the end)
        txt = []
        for j in sorted(top_r):
            k = ny - 1 - j  # border between file rows k-1 and k
            border = "band border" if k % rows == 0 else ""
            txt.append(f"{0.5 * (lat[j] + lat[j + 1]):.2f}N {jr[j]:.2f} {border}")
        print("  rows   :", "; ".join(txt), f"(typical {np.nanmedian(jr):.2f})")
        top_c = np.argsort(jc)[::-1][:6]
        txt = [f"{0.5 * (lon[i] + lon[i + 1]):.2f} {jc[i]:.2f}" for i in sorted(top_c)]
        print("  columns:", "; ".join(txt), f"(typical {np.nanmedian(jc):.2f})")

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})
    fig, axs = plt.subplots(2, 2, figsize=(17.4 / 2.54, 9 / 2.54), sharex=True)
    for ax, (name, f, (v0, v1)) in zip(axs.flat, fields, strict=True):
        m = ax.pcolormesh(lon, lat, f, vmin=v0, vmax=v1, cmap="viridis")
        ax.set_title(name, fontsize=7)
        ax.set_xlim(-130, -60)
        ax.set_ylim(5, 35)
        ax.set_aspect("equal")
        fig.colorbar(m, ax=ax, shrink=0.8, pad=0.01)
    fig.tight_layout()
    out = ROOT / "figures" / "diag"
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "diag_p95.png", dpi=300)
    print(f"written {out / 'diag_p95.png'}")


if __name__ == "__main__":
    main()
