# Changelog

## [Unreleased]

### Changed

- Every input under `data/external/` (copies or symbolic links), paths of the
  template relative to the repository; README with the layout (D021).
- Relative paths in `config/paths.yaml` are relative to the repository root;
  default layout `data/external/rocloud` and `data/external/ibtracs`; README
  with where to download every input and the full sequence of commands.
- Step 01 reads ROCLOUD 3.0.0 from the published .dat files (`rocloud_dat_dir`,
  `rocloud_rain.io.read_dat`, test with a writer of the format) and logs the
  SHA-256 of its inputs (D020).
- Step 01: land is reached by the four quadrant sectors (r_ne..r_se), not by the
  circle of radius Rp (D010); remote oceanic islands left out of the land mask
  (D011); the log lists the dropped islands and compares with the circle.

### Fixed

- `read_ibtracs_status`: `usa_atcf_id` is stored per record (storm, date_time) in
  IBTrACS v04r01, not per storm; handled by `_per_record` (test added).

### Added

- Style of Figs. 7-10 (D030): "(a)" panel titles without boxes, land on top,
  inset corner chosen from the data, fixed omega levels, composite shear
  vector; correlations with Rp, Atlantic vs Pacific and MLD deepening in the
  notes; `docs/results/figs07_10.md` with the numbers for the discussion.

### Fixed

- Fig. 10 was saved with the name of the last region instead of fig10.

- Fig. 7 (D029): permutation test per cell, field significance (Livezey and
  Chen 1983), storm-level Rp trends with the supplementary figure
  `tex/fig07_supp.tex`; `permutation_trend`, `ols_trend_p`, `field_test` in
  `rocloud_rain.stats`.

- `scripts/avance_era5.py`: progress of the ERA5 downloads (files, rate, end, processes, logs).

- Regions R1-R4 by land impact (`scripts/regiones_impacto.py`, `region_rule`,
  `region_names`, D028) instead of the trend-based boxes of the draft; Fig. 7
  colour bars of S, A, D at +-10e-3/yr; `--pre-hours` sensitivity of step 06 and
  Fig. 10.

- Figure 7 (`figures/fig07_trends.py`): trends per 2-degree cell with bootstrap
  p-values and false discovery rate, bars of fixes by region (D025, D026);
  `rocloud_rain.stats`.
- Steps 05 (`workflow/05_environment.py`, ERA5 composites, annulus shear,
  cross sections) and 06 (`workflow/06_mld.py`, GLORYS pre-storm MLD anomaly)
  and Figures 8-10 (D027); `rocloud_rain.environment`, `rocloud_rain.era5`,
  `rocloud_rain.mapstyle`. `scripts/fechas_era5_regiones.py` and `--dates` and
  the vert_full group in `scripts/descargar_era5.py` for q and omega at 0.25
  degree.

- Output folders (D024): final figures in `article/v5/` (sensitivity versions in
  `extra/`, numbers in `notes/`), intermediate files in `build/`; `figures/`
  holds only code. `scripts/hacer_figuras.sh` makes every figure;
  `rocloud_rain.config.out_dirs`. Fig. 4 log drawing renamed `tex/fig04.tex`,
  the linear one `tex/fig04_linear.tex`.

- P95 map (`figures/fig_p95_map.py`, method card, D022); step 04 writes the
  number of TC extreme events per MSWEP cell (`extremes_grid.npz`). GLORYS
  decision recorded (D023).
- `scripts/diag_p95.py`: diagnostic of the straight lines of the P95 map; they
  come from MSWEP (D022 addendum), the map is kept at 0.1 degree.

- Step 03 (`workflow/03_p95.py`, `rocloud_rain.extremes.wet_percentile`): P95 of
  the wet 6-h windows per MSWEP cell, wet >= 0.25 mm and >= 1 mm. Step 04
  (`workflow/04_extremes.py`, `fix_extremes`): extreme cells per fix, quadrant
  and ring, all and over land. Figures 5 and 6 (`figures/fig05_06_extremes.py`,
  `figures/tex/body_fig05.tex`, `body_fig06.tex` and the wrappers
  `fig05.tex`, `fig06.tex` and land versions `fig05_land.tex`, `fig06_land.tex`),
  method cards, D018, D019.

- Figure 4 (`figures/fig04_land_volume.py`, `figures/tex/fig04.tex`): Rp against
  the rain volume over land in the footprint; share of the rain beyond 500 km
  with bootstrap intervals over storms (`statistics` in the configuration);
  step 02 stores land area and land rain per fix, quadrant and ring
  (`LandMask.grid_mask`, cached `land_mask_mswep.npz`); D015.
- One rule for quadrants (D016): all quadrants and fixes in every figure, cloud
  only as sensitivity in the notes (`quadrants.main`, `quadrants.sensitivity`,
  `selection.quadrant_use`, `selection.fix_use`).

- Figure 3 (`figures/fig03_seasonal_maps.py`): seasonal maps of rain rate, Rp, A,
  S, D; step 02 also writes `rain_season_grid.npz` (`rocloud_rain.rain.SeasonGrid`);
  map helpers of the draft in `rocloud_rain.maps` (C67); cmcrameri; D014.

- Step 02 (`workflow/02_rain_per_fix.py`, `rocloud_rain.rain`): MSWEP 6 h rain per
  fix, quadrant and 50 km ring inside the ROCLOUD footprint (area, rain, wet
  area, wet rain, cells), tests; Figure 2 (`figures/fig02_profiles.py`,
  `figures/tex/fig02.tex`), quadrant and category line styles, method card,
  D013.

- Figure 1 (`figures/fig01_structure.py`, `figures/tex/fig01.tex`), common style
  `figures/tex/style.tex`, `scripts/compilar_figuras.sh` (LuaLaTeX of WSL or
  MiKTeX, PDF and 600 dpi PNG), method card `docs/methods/fig01.md`, D012;
  `rocloud_rain.io.read_flagged_fixes` (keeps the basin label "NA"); poppler.

- `scripts/descargar_era5.py`: ERA5 download (groups sst, wind, vert; monthly
  means with `--monthly`); cdsapi, eccodes and cfgrib in `environment.yml`; D009.

- Step 01 (`workflow/01_select_fixes.py`): readers of the ROCLOUD 3.0.0 fixes and
  IBTrACS status (`rocloud_rain.io`), land mask from Natural Earth 10m
  (`rocloud_rain.geometry`), flags and storm sample (`rocloud_rain.selection`),
  method card `docs/methods/sample.md`, decisions D003-D008.

- Repository skeleton: configuration (`config/analysis.yaml`, `config/paths.example.yaml`),
  configuration loader with checks and category labels (`rocloud_rain.config`),
  tests, method card template, decision log.
