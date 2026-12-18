# Figure 3. Seasonal maps of TC rain rate, size and structure

## Question

Where and in which part of the season the TCs of the sample bring more rain,
are larger and are more or less asymmetric, solid and dispersed (section 3.1).

## Data

MSWEP V3.16 6-h accumulations, ROCLOUD 3.0.0 (r_mean, A, S, D), step 01
sample, May-November 1998-2025.

## Sample

All fixes and all quadrants of the sample (D016).

## Method

Seasons May-Jun, Jul-Sep, Oct-Nov (by the month of the fix). Map cells of 1
degree, 130-60W, 5-35N.

1. Rain rate (step 02, `SeasonGrid`): for each MSWEP cell, the sums over the
   fixes of the season of P a and a over the cells inside the footprint of the
   four quadrants, and the number of fixes that cover it. On a 1 degree cell:
   R = sum(P a) / sum(a) / 6 h, the mean rate of the cell while it is inside a
   TC footprint (dry times included). Drawn where at least 2 fixes cover the
   cell (largest cover of its MSWEP cells).
2. Rp, A, S, D: mean over the fixes centred in the 1 degree cell, drawn where
   there are at least 2 fixes.

Maps drawn with the helpers of the draft (`rocloud_rain.maps`, ported from
funciones_ape.py) and its colour maps (Crameri navia_r and roma_r); Rp uses
the sequential batlow instead of the diverging vik of the draft, whose white
centre (600-700 km, the most common sizes) looked like the empty cells.

## Parameters

`rainfall.seasons`, `map_bin_deg` 1, `map_min_fixes` 2.

## Units and normalisation

Rate in mm h-1 (6-h mean, as Fig. 2); Rp in km; A, S, D dimensionless. Colour
ranges fitted to the cells (Rp 400-900 km, A, S, D 0.2-0.8); values beyond
take the colour of the arrows.

## Uncertainty and sample size

Cells with fewer than 2 fixes are blank. Numbers of fixes per season and cell
statistics in `article/v5/notes/fig03_notes.txt`.

## Limitations

Column 1 is conditional on a TC footprint being over the cell, not a
climatology of TC rain: cells crossed by few storms carry their rain alone.
Columns 2-5 locate a storm at its centre, not over its whole footprint.

## Reproduce

```bash
python workflow/02_rain_per_fix.py
python figures/fig03_seasonal_maps.py
```

## Caption

Figure 3. Seasonal mean distribution of TC rain rate and structure for the
sample (1998-2025), in cells of 1 degree, for May-June (a-e), July-September
(f-j) and October-November (k-o). (a, f, k) 6-h mean rain rate (mm h-1) while
the cell is inside the ROCLOUD footprint; (b, g, l) mean size
Rp; (c, h, m) asymmetry A; (d, i, n) solidity S; (e, j, o) dispersion D of the
fixes centred in the cell. Cells with fewer than 2 fixes are blank.

## History

D014, D016.
