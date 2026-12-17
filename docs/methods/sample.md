# Sample of storms and fixes

Card for section 2.1 of the article. Numbers come from
`data/processed/01_select_fixes.log` and `sample_summary.csv`.

## Question

Which tropical cyclones and which fixes enter the analysis of size and rainfall.

## Data

ROCLOUD 3.0.0 (`rocloud_fixes.csv`; Zenodo 10.5281/zenodo.25255323; database
Mendeley Data 10.17632/5bpzbwhynd.3), IBTrACS v04r01 (usa_status), Natural
Earth 10m admin 0 countries.

## Method

1. ROCLOUD selection: storms of the North Atlantic and eastern Pacific with at
   least three fixes in 130-60W, 10-35N, whole track until the first fix
   north of 35N.
2. Usable fix: 00/06/12/18 UTC, May-November 1998-2025, IBTrACS usa_status
   not EX, LO, DB or WV, four quadrant radii available.
3. Storm sample: storms with at least one usable fix whose circle of radius
   Rp reaches land of Mexico, Central America or the Caribbean. Distances on a
   sphere of radius 6371.0088 km to the nearest coastline vertex (Natural
   Earth 10m, ~1 km spacing); a centre over land counts as reaching land.
4. Intensity category from the maximum sustained wind (1-min, kt): TD < 34,
   TS 34-63, H1-2 64-95, H3-5 >= 96.

## Parameters

`period`, `tracks`, `land`, `categories_kt` in `config/analysis.yaml`.

## Limitations

Rp includes quadrants without cloud (radius r_out of the W06 profile); the log
lists the storms that reach land only through such fixes.

## Reproduce

```bash
python workflow/01_select_fixes.py
```

## History

D003-D007 in `docs/decisions.md`.
