# Figure 1. Structure of the cyclones of the sample by category and basin

## Question

How large and how asymmetric are the tropical cyclones that reach Mexico,
Central America and the Caribbean, and how do quadrant radii and the global
metrics A, D and S change with intensity and between basins (section 2.1).

## Data

ROCLOUD 3.0.0 quadrant radii (r_ne, r_nw, r_sw, r_se) and metrics asymmetry
(A), dispersion (D) and solidity (S); flags of step 01.

## Sample

Fixes with `in_sample` (step 01, `docs/methods/sample.md`): May-November
1998-2025, synoptic hours, usa_status not EX/LO/DB/WV, storms whose quadrant
footprint reaches land. Numbers by category and basin in
`figures/data/fig01_labels.tex` and `fig01_notes.txt`.

- Upper row: each quadrant radius only where that quadrant comes from clouds
  (letter C of radius_source); n differs between quadrants (D007).
- Lower row: A, D and S of the fixes with four cloud quadrants (CCCC).

## Method

Box plot per quadrant (or metric), category and basin: median, first and third
quartiles (linear interpolation), Tukey whiskers (most extreme value within
1.5 IQR of the box), mean as a white circle, values beyond the whiskers as
crosses. Statistics computed in Python and drawn by pgfplots.

## Parameters

`categories_kt` (TD < 34, TS 34-63, H12 64-95, H35 >= 96 kt), `land`,
`quadrants` in `config/analysis.yaml`.

## Units and normalisation

Radii in km. A, D and S are dimensionless; D can exceed 1. The lower axis ends
at 1.5: the number of D values above it is written at the top edge with an
arrow.

## Uncertainty and sample size

Number of fixes per basin under each title (upper row: fixes of the category;
lower row: CCCC fixes). The box plots show spread; no test is drawn.

## Limitations

Fixes of the same storm are not independent. Radii of quadrants without cloud
(r_out of the W06 profile) are left out, so weak systems with poor cloud
organisation are under-represented in the quadrants they lack.

## Reproduce

```bash
python workflow/01_select_fixes.py
python figures/fig01_structure.py
bash scripts/compilar_figuras.sh fig01
```

## Caption

Figure 1. Structure of the tropical cyclones whose cloud shield reaches
Mexico, Central America or the Caribbean (May-November 1998-2025), by
intensity category and basin (purple: North Atlantic; green: eastern North
Pacific). (a-d) Quadrant radii (RNE, RNW, RSW, RSE), using only quadrants
whose radius comes from clouds. (e-h) Asymmetry (A), dispersion (D) and
solidity (S) of fixes with the four radii from clouds; arrows give the number
of D values above 1.5. Boxes: quartiles and median; whiskers: 1.5 times the
interquartile range; circles: mean; crosses: outliers. Numbers under each title
are the fixes of each basin.

## History

D007 (quadrants without cloud), D010-D011 (sample), D012 (changes to the figure
of the draft).
