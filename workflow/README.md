# Workflow

Numbered steps; each reads `config/analysis.yaml` and writes to
`data/interim/` or `data/processed/`. A step never draws a figure.

Planned order (filled in as each step is written and tested):

| Step | Output | Feeds |
|---|---|---|
| 01_select_fixes | fixes of the period, months, hours and categories | all |
| 02_rain_per_fix | MSWEP 6 h inside each quadrant mask: ring profiles, r*, volume, rain fraction | Figs 2, 3, 4 |
| 03_p95 | percentile threshold per grid cell at the chosen time scale | P95 map, extremes |
| 04_extremes | extreme cells per fix with distance, azimuth, quadrant, land flag | Figs 3, 5, 6 |
| 05_environment | storm-centred ERA5 and GLORYS composites, large vs small storms | Figs 8, 9, 10 |
| 06_trends | regional and gridded trends with field significance | Fig. 7 |
