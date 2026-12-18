# Figure 2. Radial profiles of rain rate by quadrant and by category

## Question

How the TC rain rate changes with distance from the centre inside the ROCLOUD
footprint, by quadrant and by intensity, in each basin (section 3.1).

## Data

MSWEP V3.16, 6-h accumulations (T-6 h, T], 0.1 degree, 140-60W, 5-35N,
May-November 1998-2025; ROCLOUD 3.0.0 quadrant radii; step 01 sample.

## Sample

Fixes with `in_sample` and a 6-h window in the files (step 02 log). Only the
all quadrants (cloud or r_out, D016); cloud quadrants only as sensitivity in the
notes.

## Method

1. Step 02 (`workflow/02_rain_per_fix.py`, `rocloud_rain.rain`): for each fix,
   every MSWEP cell whose great-circle distance r from the centre is within
   the radius of its own quadrant (bearing NE [0, 90), SE [90, 180), SW
   [180, 270), NW [270, 360)) is assigned to the ring k with
   50 k <= r < 50 (k + 1) km. Stored per fix, quadrant and ring: area A and
   rain V = sum(P_i a_i), with P_i the 6-h accumulation (mm) and a_i the exact
   cell area on the sphere (km2).
2. Rate of a ring for a group of fixes and quadrants:
   R_k = sum V / sum A / 6 h (mm h-1), an area-weighted mean that includes dry
   cells.
3. Panels (a-b): each quadrant separately; panels (c-d): the four quadrants of
   each fix pooled, by category.
4. A ring is drawn only where at least `min_fixes_per_ring` fixes have area in
   it; beyond the footprint nothing is added (no zeros).

## Parameters

`rainfall.ring_width_km` 50, `max_radius_km` 3000 (stored), `profile_max_km`
2000 (drawn), `min_fixes_per_ring` 30; `categories_kt`; `quadrants`.

## Units and normalisation

Rate in mm h-1: the 6-h accumulation divided by 6, i.e. the mean rate over the
window, not an hourly intensity (hourly peaks inside the window are higher).
Distance in km; points at ring centres (25, 75, ... km).

## Uncertainty and sample size

Number of fixes per ring in the CSV files (`n_*` columns) and the notes; the
outer part of each curve rests on the largest storms only.

## Limitations

The outer rings are conditional on storm size: only storms that extend that
far contribute (the slight rise of NA RNW and RSW beyond ~800 km comes from
the largest storms only). Rings truncated by the MSWEP domain (5-35N, 140-60W) use the
cells available. Fixes of the same storm are not independent.

## Reproduce

```bash
python workflow/02_rain_per_fix.py
python figures/fig02_profiles.py
bash scripts/compilar_figuras.sh fig02
```

## Caption

Figure 2. Radial profiles of the 6-h mean rain rate (mm h-1; 6-h accumulation
divided by 6) of the tropical cyclones of the sample (May-November 1998-2025),
from MSWEP V3.16 inside the area defined by the ROCLOUD quadrant radii, in
rings of 50 km. (a-b) By
quadrant for the North Atlantic and the eastern North Pacific; (c-d) by
intensity category. Rings with fewer than 30 fixes are not shown.

## History

D007, D013, D016.
