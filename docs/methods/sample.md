# Sample of storms and fixes

Card for section 2.1 of the article. Numbers come from
`data/processed/01_select_fixes.log` and `sample_summary.csv`.

## Question

Which tropical cyclones and which fixes enter the analysis of size and rainfall.

## Data

ROCLOUD 3.0.0, read from the published files NA_TCSize_1998_2025.dat and
EP_TCSize_1998_2025.dat (Mendeley Data 10.17632/5bpzbwhynd.3; software Zenodo
10.5281/zenodo.25255323), so that anyone can rebuild the figures from the
download; their SHA-256 is written in the log of step 01 (D020), IBTrACS v04r01 (usa_status), Natural
Earth 10m admin 0 countries.

## Method

1. ROCLOUD selection: storms of the North Atlantic and eastern Pacific with at
   least three fixes in 130-60W, 10-35N, whole track until the first fix
   north of 35N.
2. Usable fix: 00/06/12/18 UTC, May-November 1998-2025, IBTrACS usa_status
   not EX, LO, DB or WV, four quadrant radii available.
3. Land: countries of the Natural Earth 10m subregions Central America and
   Caribbean plus Mexico, without Clipperton Island, Serranilla Bank and Bajo
   Nuevo Bank; continental countries keep only the islands within 150 km of
   their mainland (D011).
4. Storm sample: storms with at least one usable fix whose footprint reaches
   land. Footprint: the four quadrant sectors with radii r_ne, r_nw, r_sw,
   r_se; a coastline vertex counts for the quadrant of its bearing from the
   centre when it lies within that quadrant's radius, and a centre over land
   counts as reaching land (D010). Distances on a sphere of radius 6371.0088
   km (Natural Earth 10m vertices, ~1 km spacing).
5. Intensity category from the maximum sustained wind (1-min, kt): TD < 34,
   TS 34-63, H1-2 64-95, H3-5 >= 96.

## Parameters

`period`, `tracks`, `land`, `categories_kt` in `config/analysis.yaml`.

## Limitations

Quadrants without cloud take r_out of the W06 profile; the log lists the
storms that reach land only through such quadrants. The log also gives the
sample with the circle of radius Rp for comparison.

## Reproduce

```bash
python workflow/01_select_fixes.py
```

## History

D003-D007, D010, D011 in `docs/decisions.md`.
