# Workflow

Numbered steps; each reads `config/analysis.yaml` and writes to
`data/interim/` or `data/processed/`. A step never draws a figure.

Planned order (filled in as each step is written and tested):

| Step | Output | Feeds |
|---|---|---|
| 01_select_fixes | `data/processed/fixes.csv` (every fix with its flags), `sample_summary.csv`, log | all |
| 02_rain_per_fix | `data/interim/rain_rings.npz`: MSWEP 6 h area, rain and wet rain per fix, quadrant and 50 km ring inside the quadrant radii | Figs 2, 4 |
| 03_p95 | `data/processed/mswep_6h_p95.nc`: P95 of the wet 6-h windows per MSWEP cell (wet >= 0.25 and >= 1 mm) | P95 map, extremes |
| 04_extremes | `data/interim/extremes_rings.npz`: extreme cells per fix, quadrant and 50-km ring, all and over land, both thresholds | Figs 5, 6 |
| 05_environment | storm-centred ERA5 and GLORYS composites, large vs small storms | Figs 8, 9, 10 |
| 06_trends | regional and gridded trends with field significance | Fig. 7 |
