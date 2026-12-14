# rocloud-rain

Analysis code for the article *Influence of Tropical Cyclone Size on Rainfall
Distribution and Extremes in Middle Americas* (Perez-Estrada, Farfán,
Appendini, Jaramillo-Moreno and Dominguez, in preparation).

Every figure of the article is produced by one script from data computed by a
numbered workflow, with all parameters in `config/analysis.yaml` and its method
written in `docs/methods/`. The repository is private until the article is
submitted.

> **Status:** skeleton (version 0.1.0.dev0). The workflow starts once ROCLOUD
> 3.0.0 is released.

## Data

| Input | Version | Use |
|---|---|---|
| ROCLOUD database | 3.0.0 ([apereze/rocloud](https://github.com/apereze/rocloud)) | tracks, quadrant radii, A, D, S, RPB |
| MSWEP | V3.16, 6-hourly accumulations, May–November | rainfall, extremes |
| ERA5 | hourly, pressure levels and SST | environmental composites |
| GLORYS12 | daily mixed layer depth | upper-ocean composites |

None of the data is versioned. Local paths go in `config/paths.yaml`
(copy `config/paths.example.yaml`).

## Reproduce

```bash
conda env create -f environment.yml
conda activate rocloud-rain
pip install -e ".[dev]"
cp config/paths.example.yaml config/paths.yaml   # then edit the paths
python -m pytest
```

The workflow steps (`workflow/`) and the figure scripts (`figures/`) are added
one by one; each step lists the command that runs it.

## Figures

| Figure | Script | Method | Status |
|---|---|---|---|
| 1 | – | – | to do |
| 2 | – | – | to do |
| 3 | – | – | to do |
| 4 | – | – | to do |
| 5 | – | – | to do |
| 6 | – | – | to do |
| P95 map | – | – | to do |
| 7 | – | – | to do |
| 8–9 | – | – | to do |
| 10 | – | – | to do |

## Layout

```
config/            analysis.yaml (all parameters), paths.example.yaml
src/rocloud_rain/  package: readers, geometry, rainfall, extremes, environment, trends
workflow/          numbered steps that write data/processed/
figures/           one script per figure -> figures/data/*.csv -> figures/tex/*.tex (pgfplots)
docs/methods/      one method card per figure
docs/decisions.md  every analysis decision with its measured effect
tests/             pytest, run locally
data/              not versioned: interim/, processed/, external/
```

## License

MIT (see `LICENSE`).
