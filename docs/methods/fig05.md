# Figure 5. Where the extreme events fall: quadrant and 200-km ring

## Question

How the extreme 6-h rain events inside the ROCLOUD footprint are distributed
around the centre (quadrant and distance), by basin and category (section 3.2).

## Data

MSWEP V3.16 6-h accumulations; P95 of step 03; ROCLOUD 3.0.0 radii; step 01
sample, May-November 1998-2025.

## Sample

All fixes and quadrants (D016). Two versions: all cells of the footprint
(`fig05_all`) and only cells over the land of the selection (`fig05_land`).

## Method

1. Step 03: for each MSWEP cell, P95 of its wet 6-h windows (>= 0.25 mm, the
   1 mm/d of ETCCDI as a rate; sensitivity >= 1 mm), 1998-2025, May-November,
   Hyndman and Fan type 8, no sufficiency filter (p_wet_raw).
2. Step 04: for each fix, the cells inside the footprint whose accumulation
   ending at the time of the fix is above their P95. Each such cell is one
   extreme event. Counted per quadrant and 50-km ring, all and over land.
3. Figure: rings of 200 km (the last >= 1000 km), drawn with equal widths as
   in the draft; colour = % of the extreme events of the panel (basin and
   category) in each sector. The 24 sectors of a panel add up to 100 %, as the
   caption of the draft states. (The code of the draft divided by the total of
   each quadrant, so its panels added up to 400 %.)

## Parameters

`extremes` (percentile 95, wet_threshold_mm 0.25, sensitivity 1.0,
ring_width_km 200, ring_max_km 1000); `quadrants.main`; `categories_kt`.

## Units and normalisation

% of the extreme events of each panel. Number of events under each panel.
Outer rings cover more area; the notes give, per 200-km ring, the % of the
footprint cells that are extreme, which corrects for area.

## Uncertainty and sample size

Share of events within 200 km with 95 % bootstrap intervals over storms, for
both wet thresholds, in `figures/data/fig05_06_notes.txt`.

## Limitations

An event is a 0.1-degree cell at one 6-h time: a large rain area counts as
many events. Fixes 6 h apart can share the same rain.

## Reproduce

```bash
python workflow/03_p95.py
python workflow/04_extremes.py
python figures/fig05_06_extremes.py
bash scripts/compilar_figuras.sh fig05_all fig05_land
```

## Caption

Figure 5. Distribution of the extreme 6-h rain events (MSWEP V3.16 cells above
their wet-window P95) inside the ROCLOUD footprint of the TCs of the sample
(May-November 1998-2025), by quadrant and 200-km ring from the centre (the
outer ring is >= 1000 km), for the North Atlantic (a-d) and the eastern North
Pacific (e-h) and each intensity category. Colours: % of the extreme events
of each panel; n: number of events.

## History

D016, D018.
