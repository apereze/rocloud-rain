# Figure 7. Trends of TC size and structure, and fixes by region

## Question

Where have the size (Rp) and the structure (S, A, D) of the TCs changed over
1998-2025, and how are the fixes of each region R1-R4 distributed by category
(section 3.3).

## Data

ROCLOUD 3.0.0 (`NA_` and `EP_TCSize_1998_2025.dat`), through step 01.

## Sample

`trends.fixes: usable`: every usable ROCLOUD fix of the domain (synoptic,
1998-2025, May-November, status not EX/LO/DB/WV, with radii), not only the
storms that touch land, as the draft (D026). The land sample (`in_sample`) is a
sensitivity in the notes. All quadrants (D016).

## Method

1. Cells of 2 x 2 degrees over 130-60 W, 6-36 N.
2. In each cell, annual mean of the variable over the fixes of the year.
3. Cells with at least `min_years` (10 of 28) years with fixes.
4. Trend: OLS slope of the annual means against the year.
5. p-value: 3000 bootstrap resamples of the (year, mean) pairs (as the draft);
   p = 2 min(P*(b <= 0), P*(b >= 0)), with the +1 correction.
6. Field significance: Benjamini-Hochberg false discovery rate over the cells
   of each variable, alpha_FDR = 0.10 (Wilks 2016); white crosses. The notes
   give how many cells pass p < 0.10 locally and how many would pass by chance.
7. Bars: number of 6-h fixes by category with the centre inside each box.
8. Notes: trend of the annual mean over the fixes inside each box with its
   bootstrap interval.

## Parameters

`trends` (fixes, cell_deg, lon, lat, variables, min_years, bootstrap_n,
alpha_fdr), `regions`, `categories_kt`, `statistics.seed`.

## Units and normalisation

Rp in km per year; S, A and D are dimensionless, in 1e-3 per year. Colour bars
+-15 km/yr (as the draft) and +-10e-3/yr: the 5-95 % range of the cell trends is
about +-9e-3/yr, and the +-2e-3/yr of the draft saturated almost every cell.

## Uncertainty and sample size

Crosses only where the trend survives the FDR control; the cells with fewer
than 10 years are left blank. Bars give the counts (fixes; storms in the notes).

## Limitations

Annual means of a few fixes are noisy; a cell mixes storms of different
intensity and stage. The bootstrap of pairs ignores autocorrelation between
years. Trends describe the sampled storms, not the climate of TC size.

## Result (ROCLOUD 3.0.0, 1998-2025)

No cell passes the FDR in any variable; the cells with local p < 0.10 are about
as many as expected by chance (Rp 35 of 235, ~24 expected). Without trends
there is nothing to select regions by: R1-R4 now follow land impact (D028).
EP-wide, A rises (+2.3e-3/yr, p = 0.004) through a step around 2003, a possible
artefact of the satellite input.

## Text to check

The draft calls S "convective fraction", A "total extent area" and D "radial
density"; in ROCLOUD they are solidity, asymmetry and dispersion (as Fig. 3).
Period 2000-2024 -> 1998-2025; "storm frequency" in the bars -> 6-h fixes; the
text of section 3.3 on Rp growing in the Gulf and the Caribbean and the choice
of the regions by their trends must change (D028).

## Reproduce

```bash
python workflow/01_select_fixes.py
python workflow/02_rain_per_fix.py       # land mask of the region rule
python scripts/regiones_impacto.py       # R1-R4 (D028)
python figures/fig07_trends.py
```

## Caption

Figure 7. Trends 1998-2025 of the annual mean of (A) mean radius Rp, (B)
solidity S, (C) asymmetry A and (D) dispersion D of the TCs in 2 x 2 degree
cells with at least 10 years of data (OLS; Rp in km yr-1; S, A, D in 1e-3
yr-1). No trend is significant under a false discovery rate of 0.10 (bootstrap
p-values, 3000 resamples). Dashed boxes in (A): regions R1-R4, the coastal boxes
where land-impacting TCs spend most time. (E-H) Number of 6-h fixes by category
within each region.

## History

D025, D026, D028.
