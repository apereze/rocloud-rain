# Figure 4. Mean radius and rain volume over land per fix

## Question

How much rain can a TC bring to Mexico, Central America and the Caribbean at
each synoptic time, inside the area that ROCLOUD assigns to it, and how does
that change with its size and intensity (section 3.1)? Text numbers: how much
of that rain falls beyond the fixed radius of 500 km of the methods cited in
section 2.2.

## Data

MSWEP V3.16 6-h accumulations; ROCLOUD 3.0.0 quadrant radii and r_mean; land of
the selection (Natural Earth 10m, step 01, D011); May-November 1998-2025.

## Sample

All fixes and quadrants of the sample with a 6-h window (D016). Figure: fixes
whose footprint covers land.

## Method

1. Step 02 stores, per fix, quadrant and 50-km ring, the rain P_i a_i of the
   cells inside the quadrant radii, and the same over land (cell centre inside
   the land polygons).
2. V_land = sum over quadrants and rings of the land rain, in km3 per 6 h
   (1 mm km2 = 1e-6 km3; 1 km3 = 1e9 m3). Scatter of Rp against V_land,
   coloured by category with the contrasting palette of the draft (Spectral:
   teal, light green, yellow, orange; larger marks for stronger storms).
   `fig04.tex` has the linear y axis of the draft; `fig04_log.tex` the same
   figure with a logarithmic y axis (most fixes have V_land below 1 km3, so the
   linear axis crowds them near zero). Its axis starts at 0.001 km3 (1e6 m3)
   per 6 h, `rainfall.fig04_log_min_km3`; footprints that only touch the coast
   fall below it, and the notes give how many (and how many have no rain). Spearman rank correlations in the notes.
3. Text: share of the footprint rain, and of the land rain, at r >= 500 km
   (rings from 500 km on), as the ratio of sums over the fixes of a group; and
   share of fixes with at least one quadrant radius >= 500 km. 95 % intervals:
   percentile bootstrap over storms (2000 resamples; all fixes of a storm
   together, since they are not independent).

## Parameters

`rainfall.fixed_radius_km` 500; `statistics` (bootstrap_n 2000, ci_percent 95,
seed); `quadrants.main`; `categories_kt`.

## Units and normalisation

Rp in km; V_land in km3 per 6 h; shares in % of the rain of the group.

## Uncertainty and sample size

Fixes over land per basin in the titles; per category, rho and the bootstrap
intervals in `figures/data/fig04_notes.txt` and `fig04_beyond500.csv`.

## Limitations

V_land depends on how much of the footprint lies over land, which depends on
the track as much as on the size. Cell centres decide land; coastal cells are
all or nothing at 0.1 degree.

## Reproduce

```bash
python workflow/02_rain_per_fix.py
python figures/fig04_land_volume.py
bash scripts/compilar_figuras.sh fig04 fig04_log
```

## Caption

Figure 4. Mean radius Rp against the rain volume over land inside the ROCLOUD
footprint (km3 per 6 h; MSWEP V3.16 6-h accumulations times cell area, cells
over Mexico, Central America and the Caribbean) for each fix whose footprint
covers land, in (a) the North Atlantic and (b) the eastern North Pacific
(May-November 1998-2025), coloured by intensity category.

## History

D015, D016.
