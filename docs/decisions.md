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

## D010. Footprint of the land selection: the four quadrant radii (2026-12-17)

A fix reaches land when a land vertex lies within the radius of its own
quadrant (r_ne, r_nw, r_sw, r_se; quadrant from the great-circle bearing from
the centre, NE [0, 90), SE [90, 180), SW [180, 270), NW [270, 360)), or the
centre is over land. Replaces the circle of radius Rp of D005: with a median
Rp of ~620 km the circle let ~85 % of the storms in and ignores the asymmetry
that ROCLOUD measures. The circle is still computed (touches_land_circle) and
reported in the log; `land.footprint: circle` restores it. A storm enters
only through quadrants without cloud when no fix has the centre on land or a
cloud quadrant (letter C of radius_source, order NE NW SW SE) reaching land.

## D011. Remote oceanic islands are not land of the selection (2026-12-17)

Clipperton Island, Serranilla Bank and Bajo Nuevo Bank are excluded, and the
continental countries (Mexico, Belize, Guatemala, Honduras, El Salvador,
Nicaragua, Costa Rica, Panama) keep only the islands within 150 km of their
mainland. This drops Revillagigedo (Socorro, San Benedicto, Clarion) and
Guadalupe (Mexico) and Isla del Coco (Costa Rica), among others: the circles
of 404 of the 480 eastern Pacific storms covered one of these islands. The
Caribbean island countries keep all their islands. The dropped parts are
listed in the log.

## D012. Figure 1 keeps the layout of the draft (2026-12-17)

Same 2 x 4 layout, box plots and colours (purple NA, green EP) as the draft.
Changes, all of presentation or of the sample already decided: legend of the
basins (missing), axis labels with units, sample size per basin, panel letters
(a)-(h) in lower case so that they are not confused with the metrics A, D, S,
radii only from cloud quadrants and A/D/S only from CCCC fixes (D007), lower
axis up to 1.5 so that D > 1 is visible (the draft cut it at 1), whiskers with
caps. Statistics in Python; boxes drawn as TikZ paths from the table, because
the boxplot handler of pgfplots 1.18 has no table input.

## D013. Figure 2: same profiles, corrected computation (2026-12-17)

Same four panels as the draft (quadrants and categories, NA and EP, rings of
50 km, linear axes, same colours). Corrections of the computation of the
draft, which the text already described as done: (1) only the cells inside
the ROCLOUD quadrant radii enter (the draft used a box of R_max + 1 degree);
(2) rate in mm h-1 from the 6-h accumulation / 6 (the draft plotted MSWEP V2.8
3-hourly accumulations labelled mm h-1, confidence 0.8, so its values are
about three times too large); (3) area-weighted means; (4) rings beyond the
footprint are not filled with zeros and a ring needs at least 30 fixes.
Distances on a sphere as in D010.

## D014. Figure 3 keeps its 3 x 5 maps; column 1 is the mean rain rate (2026-12-17)

Same seasons, variables, 1 degree cells, extent and colour maps as the draft,
drawn with the ported funciones_ape helpers. Column 1 now shows what its
caption and the text call "average precipitation": the 6-h mean rain rate of
each cell while it is inside a TC footprint (cloud quadrants). The code of the
draft plotted the mean of the extreme 3-h values instead, without units.
Columns 2-5 use all fixes of the sample, as the draft (see D016). A cell needs at least 2 fixes (the draft
drew single fixes; 3 removed ~60 % of the cells of May-Jun and Oct-Nov).
Colour ranges fitted to the data (Rp 400-900 km, A, S, D 0.2-0.8, arrows
beyond) so that the contrasts are visible; titles "Mean ..." in bold as the
draft; lower-case panel letters as Figs 1-2; longitude ticks 120, 100, 80 W.

## D015. Figure 4: rain volume over land against Rp (2026-12-17)

The figure keeps the two scatter panels of the draft (NA, EP; Rp on x; one
point per fix coloured by category; linear axes). Its y axis, millimetres
summed over grid cells with a hidden filter below 2000, becomes the rain
volume over the land of the selection inside the footprint, V_land = sum(P a)
in km3 per 6 h, for the fixes whose footprint covers land: the rain that the
ROCLOUD area can bring to Mexico, Central America and the Caribbean (Adolfo,
17 Dec). The share of the footprint rain (all and over land) beyond 500 km, the
fixed radius of the methods cited in section 2.2, goes to the text with 95 %
intervals from a bootstrap over storms (fixes of a storm resampled together).

## D016. One rule for quadrants: the ROCLOUD radius is the outer size (2026-12-17)

ROCLOUD measures the farthest cloud, but the article uses its radius as the
outer size of the cyclone: from clouds or, in a quadrant without cloud, from
r_out of the W06 profile. Rain is therefore sought inside the whole potential
area, even where there is no deep convection. Every quadrant and every fix
enter all figures (`quadrants.main: all`); cloud quadrants only and CCCC fixes
are the sensitivity given in the notes (`quadrants.sensitivity`). Replaces the
cloud-only rule of D007 and the exception written in D014.

## D017. Colours of Figs 3 and 4 (2026-12-17)

Fig. 3: Rp in the sequential Crameri batlow, because the white centre of vik
(600-700 km) could not be told apart from the empty cells. Fig. 4: the
contrasting categorical palette of the draft (Spectral) with marks growing
with intensity; the brown palette of Fig. 2 made the dense scatter unreadable.
A logarithmic version of Fig. 4 is also produced (fig04_log.tex) for Adolfo to
choose.

## D018. Extremes and Figures 5-6 (2026-12-17)

Threshold: P95 of the wet 6-h windows of each MSWEP cell, 1998-2025, wet >=
0.25 mm (the 1 mm/d of ETCCDI, Zhang et al. 2011, as a rate) and >= 1 mm for
comparison (Adolfo: ITCHI no longer uses percentiles, so no need to match it).
An extreme event is a footprint cell above its P95 at the time of the fix
(steps 03-04). Fig. 5 keeps the polar sectors of the draft (rings of 200 km,
equal widths, lipari colours) with the normalisation its caption states
(% of the events of the panel; the draft code normalised each quadrant to
100 %). Fig. 6 keeps the stacked histogram by category and the box below
(whiskers at 5-95 %, mean as a red circle), with the same y axis in both
panels. Both figures are produced for all cells and for land cells, so that
Figs 5 and 6 can share one domain (the draft mixed them).

## D019. Figures 5-6 use all cells of the footprint (2026-12-17)

Adolfo chose the domain "all" for both figures (`fig05.tex`, `fig06.tex`):
over land, the position of the coast relative to the track dominates (in the
eastern Pacific most land extremes fall in the NE quadrant because Mexico lies
there), so the land version mixes geography with storm structure. The land
versions stay as sensitivity (`fig05_land.tex`, `fig06_land.tex`) and their
numbers go to the text. The number of events per panel is no longer printed
in Fig. 5 (it is in the notes); the x axis of Fig. 6 ends at 1600 km.

## D020. ROCLOUD is read from the published .dat files (2026-12-17)

Step 01 reads NA_TCSize_1998_2025.dat and EP_TCSize_1998_2025.dat, the files of
the ROCLOUD 3.0.0 database that anyone can download (Mendeley Data v3), instead
of the csv of the production run, so that the figures can be rebuilt from the
public version (Adolfo). The reader (`rocloud_rain.io.read_dat`) follows
database_README_v3.txt, reads the fix lines by tokens so that a -9999.00 wider
than its column cannot shift the fields, and was checked against the csv
(21 635 fixes, every field equal to 0.01). The log of step 01 records the
SHA-256 of the input files. The csv stays as a development option
(`rocloud_fixes`).

## D021. All inputs inside data/external (2026-12-17)

Every input of the analysis is read from `data/external/` (Adolfo: nothing
outside the repository, for reproducibility). ROCLOUD (.dat), IBTrACS and the
Natural Earth countries are copied there; MSWEP, ERA5 and GLORYS, tens of GB
on a data disk, enter as symbolic links. `config/paths.example.yaml` holds
these relative paths and works unchanged on any computer; `data/` is not
versioned, the README says where to download each input.

## D022. P95 map as in the draft (2026-12-17)

Two maps as the P95 figure of the draft (navia_r, buda_r, configurar_mapa):
(a) the P95 of the wet 6-h windows, now in mm per 6 h (the draft used a daily
P95 of 2000-2024); (b) the number of extreme events of the TCs per cell, now
counted inside the footprints of the sample with all quadrants. Step 04 also
writes the count per MSWEP cell (`extremes_grid.npz`). The notes give the
share of the P95 exceedances of each cell that happen under a TC footprint.

## D023. GLORYS: the file prepared by Alejandro, 1998-2024 (2026-12-17)

Mixed layer depth from `BR_GLORYS_mlotst_1993_2024.nc` (daily mlotst,
1993-01-01 to 2024-12-31, 10-30N, 135-65W, 1/12 degree), prepared by Alejandro
from the GLORYS12V1 reanalysis (cmems_mod_glo_phy_my_0.083deg_P1D-m, both
parts from the reanalysis, no interim). No download of 2025: Fig. 10 covers
1998-2024 and its climatology is 1998-2024. R1-R4 lie inside the file; maps
or composites beyond 10-30N or 135-65W have no MLD.

Addendum (2026-12-17). The map shows straight lines and blocks (e.g. 93.3 W,
15-16 N, 22-23 N) and zonal stripes over the eastern Pacific. They come from
MSWEP V3.16, not from step 03: the P95 of a cell uses only its own series, so
the bands of rows cannot change it; vertical lines cannot come from bands; the
lines remain with wet >= 1 mm and appear in the wet-window frequency
(`scripts/diag_p95.py`). Jumps of 1.5-4 mm against a typical P95 of 26 mm.
Decision: keep the map at 0.1 degree and the 0.25 mm threshold, and state the
origin of the lines in the caption; the ring statistics of Figs. 5-6 average
thousands of cells on both sides of the lines.

## D024. Output folders: article/v5 and build (2026-12-17)

`figures/` mixed code with tables, PDFs, PNGs, LaTeX logs and diagnostics. Now
`figures/` and `figures/tex/` hold only code; the final figures of the
manuscript go to `article/v5/` (PDF for the journal, 600 dpi PNG for Word), the
sensitivity versions to `article/v5/extra/`, the numbers for the text to
`article/v5/notes/`, and everything intermediate to `build/` (tables drawn by
pgfplots, LaTeX auxiliaries, diagnostics). Folders set in `output` of
analysis.yaml (v5: the version after the draft V4). None is versioned: all is
rebuilt from data/ with `scripts/hacer_figuras.sh`. Fig. 4: the log version
(chosen) is now `tex/fig04.tex`; the linear one is `tex/fig04_linear.tex`, an
extra.

## D025. Regions R1-R4 (2026-12-17; replaced by D028)

One definition for Figs. 7-10: R1 Yucatan Peninsula [-92, -88, 19, 23] (the
draft comment asks to keep only the peninsula box; the draft used the Gulf +
peninsula L-shape [-96, -88, 19, 27] minus [-96, -92, 19, 23], and its Figs. 8
and 10 mapped the whole Gulf), R2 western Caribbean [-82, -74, 17, 21], R3
eastern Pacific off southern Mexico [-100, -94, 13, 17], R4 central-eastern
Pacific [-128, -122, 21, 25] (as the draft). Maps: box + 5 degrees.

## D026. Fig. 7: all usable fixes, >= 10 years, false discovery rate (2026-12-17)

Trends of the annual means per 2-degree cell with all usable ROCLOUD fixes of
the domain, as the draft (the land sample of Figs. 1-6 would leave R4 and the
open ocean almost empty; it stays as a sensitivity). A cell needs 10 of the 28
years (the draft: 3, which gave trends from three annual means). Bootstrap
p-values of the draft (3000 resamples of the pairs) with Benjamini-Hochberg
FDR control, alpha_FDR = 0.10 (Wilks 2016, doi:10.1175/BAMS-D-15-00267.1):
with ~300 cells, ~30 would pass p < 0.10 by chance. Bars: 6-h fixes by
category in each box (the draft said storm frequency).

## D027. Figs. 8-10: pre-storm ocean, annulus shear, 0.25-degree cross sections (2026-12-17)

All usable fixes with the centre in a box, each weighing the same. SST and MLD
48 h before the fix: the storm cools the surface and deepens the mixed layer,
so fields at the time of the fix mix cause and effect (the draft took them at
the time of the fix). Shear and the cross sections at the time of the fix;
shear also as |mean V200 - mean V850| over the 200-800 km annulus (SHIPS) per
fix, for the text. q and omega re-downloaded at 0.25 degree and 1000-100 hPa
(as the draft), only on the days with fixes in each region and in the box
+-6 degrees of longitude (`scripts/fechas_era5_regiones.py`, group vert_full),
because at 1 degree a +-500 km section has 11 points. MLD anomaly to the
monthly climatology 1998-2024 (the draft: 1993-2024).

## D028. Regions R1-R4 chosen by land impact, not by trends (2026-12-17)

The draft chose R1-R4 where the trend map showed significant trends. With
ROCLOUD 3.0.0 and 1998-2025 no cell of Fig. 7 passes the false discovery rate
in any variable (local p < 0.10 in about the number of cells expected by
chance; also with 4- and 5-degree cells, by basin and by category), and
choosing regions by their trend and then testing it there is circular. The
regions now follow an objective rule tied to the aim of the article (rain that
reaches land), `scripts/regiones_impacto.py` with `region_rule`: 4 x 4 degree
coastal boxes (5-50 % land of the selection, so the SST and MLD composites keep
ocean) ranked by the 6-h fixes of storms whose footprint touches land (time next
to the coast, which accumulates rain), two per basin without overlap:
R1 Bay of Campeche [-96, -92, 18, 22] (203 fixes, 41 storms), R2 northwestern
Caribbean [-86, -82, 15, 19] (180, 41), R3 off Colima-Michoacan [-106, -102,
15, 19] (505, 130), R4 off Guerrero-Oaxaca [-102, -98, 13, 17] (360, 92).
Ranking by storms instead of fixes gives the same Pacific boxes; in the
Atlantic the best boxes are nearly tied (41-44 storms) and it puts the Yucatan
Channel [-89, -85, 21, 25] second. The draft boxes had 27, 38, 72 and 0 (R4)
storms touching land. Fig. 7 keeps its design and reports the absence of
significant trends (D026); the EP-wide rise of A (+2.3e-3/yr, p = 0.004) comes
from a step between 1998-2002 (~0.50) and 2003-2025 (~0.57), to be checked
against changes of the satellite input before interpreting it.

## D029. Fig. 7: permutation test per cell, field significance, storm-level trends (2026-12-18)

The bootstrap of the (year, mean) pairs of the draft is anti-conservative with
short series: with the draft criteria (>= 3 years, p < 0.10) it flags 57 of 375
Rp cells with the real years and 51-66 with the years shuffled at random
(~15 % in both cases, nominal 10 %; 17 % in cells with 3-5 years). Now:
local p-value by permutation of the annual means among the years (exact size);
FDR for the crosses (D026); field significance of each map by the count of
cells with local p < 0.10 against 500 random orders of the years applied to all
cells at once (Livezey and Chen 1983, doi:10.1175/1520-0493(1983)111<0046:SFSAID>2.0.CO;2),
which keeps the spatial correlation; and, as supplementary figure
(fig07_supp, extra/), the trend of the storm-mean Rp by basin and lifetime
maximum category (one value per storm, 95 % interval resampling storms, FDR
over the rows). Result: no map is field significant (Rp 16 cells against a
median of 23 with random years, p = 0.96; S p = 0.12; A 0.95; D 0.99); no row
of the storm-level trends passes the FDR (smallest p: EP H1-2, 0.029, among 10);
the data rule out increases larger than about 8 % (NA) and 11 % (EP) of the mean
storm Rp over 27 years. Consistent with Knaff et al. (2014,
doi:10.1175/JCLI-D-13-00096.1): no significant trend of IR-based TC size.

## D030. Style of Figs. 7-10 and composite shear vector (2026-12-18)

Panel labels as "(a)", "(b)"... in bold in the titles, lower case and without
boxes, as Figs. 1-6 and the usual style of the International Journal of
Climatology (the boxed capitals of the draft go). Maps: land drawn above the
shading (SST at 1 degree extended under the coast before contouring, only for
drawing), inset in the corner with the least ocean, meridians 120-80 W in
Fig. 7, fixed omega levels in the four cross sections, grid lines at the ticks (the
grid of configurar_mapa starts at the map edge and did not match them), SST
levels 26.5-30.5 C centred on 28.5 C (the 26-30 C of the draft left the
29-30 C of every region in two shades). The shear on the maps of
Figs. 8-9 is the magnitude of the composite shear vector mean(V200 - V850)
(step 05 keeps both; the mean magnitude, larger, keeps each storm's own
circulation). Notes add the Spearman correlation of Rp with shear, SST and
MLD, the Atlantic against the Pacific regions and the MLD deepening between
the pre-storm day and the day of the fix. Numbers for the discussion:
`docs/results/figs07_10.md`. Fig. 10 was written as "<region name>.png"
because a variable was reused; fixed.
