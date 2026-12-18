"""Percentile thresholds of the MSWEP 6-h accumulations (step 03).

The threshold of a grid cell is the q-th percentile of its wet 6-h windows
(accumulation >= wet threshold) of the base period, without a sample
sufficiency filter (p_wet_raw, C06), with the quantile of Hyndman and Fan type
8 ("median_unbiased" in numpy), as in ITCHI.
"""

from __future__ import annotations

import warnings

import numpy as np


def wet_percentile(
    stack: np.ndarray, wet_mm: float, q: float, method: str = "median_unbiased"
) -> tuple[np.ndarray, np.ndarray]:
    """Percentile q (0-100) of the wet values along axis 0, and their number.

    stack: (time, ...) accumulations in mm; NaN are missing windows.
    Cells without wet windows get NaN.
    """
    wet = np.where(stack >= wet_mm, stack, np.float32(np.nan))  # NaN >= x: False
    n_wet = np.isfinite(wet).sum(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN cells
        p = np.nanpercentile(wet, q, axis=0, method=method)
    return p.astype(np.float32), n_wet.astype(np.int32)


def fix_extremes(cells: dict | None, thresholds: np.ndarray, n_rings: int) -> dict:
    """Extreme cells of one fix per quadrant and ring, all and over land.

    cells: result of RingGrid.fix_cells (None: nothing inside).
    thresholds: (n_thr, lat, lon) percentiles on the full grid.
    Returns {"all": (n_thr, 4, n_rings), "land": (n_thr, 4, n_rings)} counts of
    cells inside the footprint with accumulation above the threshold (a NaN
    threshold never counts).
    """
    n_thr = thresholds.shape[0]
    out = {k: np.zeros((n_thr, 4, n_rings), np.int32) for k in ("all", "land")}
    if cells is None:
        return out
    nq = 4 * n_rings
    idx = cells["q"] * n_rings + cells["ring"]
    thr = thresholds[:, cells["rows"], cells["cols"]]
    for w in range(n_thr):
        ext = cells["inside"] & (cells["p"] > thr[w])
        out["all"][w] = np.bincount(idx[ext], minlength=nq).reshape(4, n_rings)
        on_land = ext & cells["land"]
        out["land"][w] = np.bincount(idx[on_land], minlength=nq).reshape(4, n_rings)
    return out
