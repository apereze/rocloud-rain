# Decisions

Every choice that changes a number of the article, with its date, the reason
and, where it applies, its measured effect against the previous version
(the draft of 2026, computed with ROCLOUD 2.3 and MSWEP V2.8 3-hourly).
Pending decisions are marked "TO DECIDE" in `config/analysis.yaml`.

## D001. A repository of its own (2026-12-14)

The analysis code of the draft lived in notebooks and scripts without a common
configuration: four definitions of region R1, category limits in km/h that
differ between figures, hard-coded paths and about twenty thousand
intermediate CSV files. `rocloud-rain` replaces it; the old code is kept only
as a reference and is not copied. Private until the article is submitted;
MIT license as `rocloud`.

## D002. One configuration file (2026-12-14)

All parameters (period, months, domain, categories in kt, regions, rings,
thresholds) live in `config/analysis.yaml` and are checked on load
(`rocloud_rain.config.check_config`). Categories are [lower, upper) intervals
in knots: TD < 34, TS 34-63, H1-2 64-95, H3-5 >= 96.

## D003. Period and climatologies (2026-12-15, 2026-12-17)

Size and rainfall over 1998-2025, May-November (C01). The same years are the
base of the MSWEP percentiles and of the SST and MLD anomalies (C64).

## D004. Fixes and windows (2026-12-15)

Only synoptic fixes (00/06/12/18 UTC, minute 0; C50). The fix at T takes the
MSWEP accumulation (T-6 h, T] as it is, without centring or interpolation
(C05): the rain is that of the six hours before the fix.

## D005. Storm status (2026-12-15)

Fixes whose IBTrACS usa_status is EX, LO, DB or WV are left out (C04), with the
IBTrACS v04r01 files of the ROCLOUD production. Fixes without a matching
IBTrACS record are kept and counted in the log.

## D006. Storm sample (2026-12-15)

A storm enters when at least one usable fix has its circle of radius Rp
(r_mean) reaching land of Mexico, Central America or the Caribbean (Natural
Earth 10m admin 0, subregions Central America and Caribbean, plus Mexico by
name; C59). All its usable fixes are kept and each carries the flag
touches_land. Storms that enter only through fixes with a wind-profile
quadrant are listed in the log.

## D007. Quadrants without cloud (2026-12-15)

Profiles and extremes by quadrant use only quadrants with cloud; analyses of
Rp use fixes with four cloud quadrants (CCCC), with all fixes as sensitivity
(C52). D stays in the article, noting that it shares Vmax and latitude with
r_out.

## D008. Extremes (2026-12-15, 2026-12-17)

Threshold: 95th percentile of the wet 6-h accumulations of each MSWEP cell
(C06), wet meaning >= 0.25 mm per 6 h (C28; 1 mm, the ITCHI definition, as
sensitivity), without the sample-sufficiency filter (p_wet_raw). The RPB is
not used in the article (C07).

## D009. ERA5 for the environmental figures (2026-12-17)

One coherent download for 1998-2025 instead of the regional crops of the
draft: 0-40N, 140-55W at 1 degree, 00/06/12/18 UTC, May-November, with
`scripts/descargar_era5.py` (GRIB, one file per group and month). Groups: SST;
u and v at 850 and 200 hPa (shear averaged in the 200-800 km annulus);
specific humidity and omega at 1000-200 hPa (10 levels, cross sections).
Monthly means of the same fields for the 1998-2025 climatology. About 4 GB.
