# Changelog

## [Unreleased]

### Changed

- Step 01: land is reached by the four quadrant sectors (r_ne..r_se), not by the
  circle of radius Rp (D010); remote oceanic islands left out of the land mask
  (D011); the log lists the dropped islands and compares with the circle.

### Fixed

- `read_ibtracs_status`: `usa_atcf_id` is stored per record (storm, date_time) in
  IBTrACS v04r01, not per storm; handled by `_per_record` (test added).

### Added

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
