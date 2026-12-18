"""Step 03: P95 of the wet 6-h windows of MSWEP V3.16 in every grid cell.

    python workflow/03_p95.py

Reads   MSWEP 6 h mswep_v3_6h_YYYY.nc of climatology.base_years (May-November)
Writes  data/processed/mswep_6h_p95.nc   p95_wet (mm per 6 h) and n_wet for the
            main and the sensitivity wet thresholds, n_valid; dims (wet, lat, lon)
        data/processed/03_p95.log

Wet window: accumulation >= extremes.wet_threshold_mm (0.25 mm, the 1 mm/d of
ETCCDI as a rate) and, for comparison, >= wet_threshold_sensitivity_mm (1 mm).
Percentile: rocloud_rain.extremes.wet_percentile (Hyndman and Fan type 8, no
sufficiency filter, p_wet_raw). The files are read in bands of rows so that
28 seasons fit in memory.
"""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np

from rocloud_rain.config import ROOT, load_config
from rocloud_rain.extremes import wet_percentile


def main() -> None:
    import xarray as xr

    cfg = load_config()
    ex = cfg["extremes"]
    y0, y1 = cfg["climatology"]["base_years"]
    mswep = Path(cfg["paths"]["mswep_6h_dir"])
    out_dir = ROOT / cfg["paths"].get("data_dir", "data") / "processed"
    out_dir.mkdir(parents=True, exist_ok=True)
    files = [mswep / f"mswep_v3_6h_{y}.nc" for y in range(y0, y1 + 1)]
    missing = [f.name for f in files if not f.exists()]
    if missing:
        raise FileNotFoundError(f"missing MSWEP 6 h files: {missing}")
    wets = [float(ex["wet_threshold_mm"]), float(ex["wet_threshold_sensitivity_mm"])]
    q, method, rows = float(ex["percentile"]), ex["quantile_method"], ex["band_rows"]

    with xr.open_dataset(files[0]) as ds:
        lat = ds["lat"].values
        lon = ds["lon"].values
        nt = [ds.sizes["time"]]
    for f in files[1:]:
        with xr.open_dataset(f) as ds:
            nt.append(ds.sizes["time"])
    flip = lat[0] > lat[-1]
    ny, nx = lat.size, lon.size
    p95 = np.full((len(wets), ny, nx), np.nan, np.float32)
    n_wet = np.zeros((len(wets), ny, nx), np.int32)
    n_valid = np.zeros((ny, nx), np.int32)
    log = []

    def say(msg: str) -> None:
        print(msg, flush=True)
        log.append(msg)

    say(f"{len(files)} seasons {y0}-{y1}, {sum(nt)} windows, grid {ny} x {nx}")
    t0 = time.time()
    for j0 in range(0, ny, rows):
        j1 = min(j0 + rows, ny)
        band = np.empty((sum(nt), j1 - j0, nx), np.float32)
        k = 0
        for f, n in zip(files, nt, strict=True):
            with xr.open_dataset(f) as ds:
                band[k : k + n] = (
                    ds["precipitation"]
                    .isel(lat=slice(j0, j1))
                    .transpose("time", "lat", "lon")
                    .values
                )
            k += n
        n_valid[j0:j1] = np.isfinite(band).sum(axis=0)
        for w, wet in enumerate(wets):
            p95[w, j0:j1], n_wet[w, j0:j1] = wet_percentile(band, wet, q, method)
        say(f"rows {j0}-{j1 - 1} done ({time.time() - t0:.0f} s)")
        del band

    if flip:  # store with latitude ascending, as the 6-h files of step 02
        lat, p95, n_wet, n_valid = (
            lat[::-1],
            p95[:, ::-1],
            n_wet[:, ::-1],
            n_valid[::-1],
        )
    ds = xr.Dataset(
        {
            "p95_wet": (("wet", "lat", "lon"), p95),
            "n_wet": (("wet", "lat", "lon"), n_wet),
            "n_valid": (("lat", "lon"), n_valid),
        },
        coords={"wet": wets, "lat": lat, "lon": lon},
        attrs={
            "title": f"P{q:g} of wet 6-h windows, MSWEP V3.16, May-Nov {y0}-{y1}",
            "quantile_method": f"numpy {method} (Hyndman and Fan type 8)",
            "sufficiency_filter": "none (p_wet_raw)",
        },
    )
    ds["p95_wet"].attrs.update(units="mm per 6 h")
    ds["wet"].attrs.update(units="mm per 6 h", long_name="wet window threshold")
    path = out_dir / "mswep_6h_p95.nc"
    ds.to_netcdf(path)
    for w, wet in enumerate(wets):
        v = p95[w][np.isfinite(p95[w])]
        say(
            f"wet >= {wet:g} mm: P{q:g} median {np.median(v):.1f} mm/6h, "
            f"p10 {np.percentile(v, 10):.1f}, p90 {np.percentile(v, 90):.1f}; "
            f"n_wet median {int(np.median(n_wet[w]))}, min {int(n_wet[w].min())}"
        )
    say(f"written {path} ({time.time() - t0:.0f} s)")
    (out_dir / "03_p95.log").write_text("\n".join(log) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
