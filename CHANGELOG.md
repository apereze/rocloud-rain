# Changelog

## [Unreleased]

### Added

- `scripts/descargar_era5.py`: ERA5 download (groups sst, wind, vert; monthly
  means with `--monthly`); cdsapi, eccodes and cfgrib in `environment.yml`; D009.

- Step 01 (`workflow/01_select_fixes.py`): readers of the ROCLOUD 3.0.0 fixes and
  IBTrACS status (`rocloud_rain.io`), land mask from Natural Earth 10m
  (`rocloud_rain.geometry`), flags and storm sample (`rocloud_rain.selection`),
  method card `docs/methods/sample.md`, decisions D003-D008.

- Repository skeleton: configuration (`config/analysis.yaml`, `config/paths.example.yaml`),
  configuration loader with checks and category labels (`rocloud_rain.config`),
  tests, method card template, decision log.
