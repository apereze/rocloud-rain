# P95 map. Extreme-rain threshold and extreme events of the TCs

## Question

What 6-h accumulation counts as extreme in each part of the region, and where
the TCs of the sample produce the most extreme events (section 3.2).

## Data

MSWEP V3.16 6-h accumulations May-November 1998-2025 (step 03); footprints of
the sample (steps 01, 04).

## Method

(a) P95 of the wet 6-h windows (>= 0.25 mm) of each MSWEP cell, Hyndman and
Fan type 8, no sufficiency filter (step 03).
(b) For each cell, number of fix times when the cell was inside a TC footprint
(all quadrants, D016) and its 6-h accumulation was above its P95 (step 04).
Notes: share of all the P95 exceedances of a cell that happen under a TC
footprint = (b) / (5 % of the wet windows of the cell), over the domain and
over the land of the selection; and the P95 with wet >= 1 mm.

## Units and normalisation

(a) mm per 6 h (the draft gave a daily P95 in mm per day; not comparable).
(b) number of events in 28 seasons.

## Limitations

Consecutive fixes 6 h apart count the same storm twice in (b) when it stays
over a cell. The share in the notes assumes 5 % of the wet windows above P95,
exact up to the discreteness of the quantile.
MSWEP V3.16 has straight discontinuities and zonal stripes (merging of its
sources, mainly over the ocean): jumps of 1.5-4 mm in the P95 at e.g. 93.3 W
and 15-16 N, present with both wet thresholds and in the wet-window
frequency. They modulate the counts of (b) along those lines. Check with
`python scripts/diag_p95.py` (writes figures/diag/, not versioned).

## Reproduce

```bash
python workflow/03_p95.py
python workflow/04_extremes.py
python figures/fig_p95_map.py
```

## Caption

Figure X. (a) 95th percentile of the wet (>= 0.25 mm) 6-h accumulations of
MSWEP V3.16, May-November 1998-2025 (mm per 6 h). (b) Number of 6-h extreme
events (accumulation above the P95 of the cell) inside the ROCLOUD footprint
of the TCs of the sample in each 0.1-degree cell. Straight discontinuities
come from the merging of the MSWEP sources.

## History

D018, D022.
