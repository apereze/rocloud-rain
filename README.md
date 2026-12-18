# rocloud-rain

Analysis code for the article *Influence of Tropical Cyclone Size on Rainfall
Distribution and Extremes in Middle Americas* (Perez-Estrada, Farfán,
Appendini, Jaramillo-Moreno and Dominguez, in preparation).

Every figure of the article is produced by one script from data computed by a
numbered workflow, with all parameters in `config/analysis.yaml` and its method
written in `docs/methods/`. The repository is private until the article is
submitted.

> **Status:** workflow steps 01-04 and Figures 1-6 done; Figures 7-10 wait for
> the ERA5 downloads.

## Data

None of the data is versioned. Each input is downloaded once and its location
written in `config/paths.yaml` (copy `config/paths.example.yaml`). Relative
paths are relative to the repository root; the default layout puts the small
inputs in `data/external/`.

| Input | Version | Where to get it | Default location |
|---|---|---|---|
| ROCLOUD database | 3.0.0: `NA_TCSize_1998_2025.dat`, `EP_TCSize_1998_2025.dat` | Mendeley Data, doi:10.17632/5bpzbwhynd.3 (software: Zenodo doi:10.5281/zenodo.25255323) | `data/external/rocloud/` |
| IBTrACS | v04r01, `IBTrACS.NA.v04r01.nc`, `IBTrACS.EP.v04r01.nc` | NOAA NCEI, doi:10.25921/82ty-9e16 | `data/external/ibtracs/` |
| MSWEP | V3.16, 6-h accumulations May-November 1998-2025 (`mswep_v3_6h_YYYY.nc`, built from the hourly product) | GloH2O (registration) | data disk |
| Natural Earth | 10m admin 0 countries | downloaded by cartopy on first use | cartopy data folder |
| ERA5 | 1998-2025, 0-40N 140-55W, 1 degree | `python scripts/descargar_era5.py` (Copernicus CDS) | data disk |
| GLORYS12 | daily mixed layer depth | Copernicus Marine | data disk |

The log of step 01 (`data/processed/01_select_fixes.log`) records the SHA-256
of the ROCLOUD files, so that results can be tied to the exact release.

## Reproduce

```bash
conda env create -f environment.yml
conda activate rocloud-rain
pip install -e ".[dev]"
cp config/paths.example.yaml config/paths.yaml   # then edit the paths
python -m pytest

python workflow/01_select_fixes.py      # sample of storms and fixes      (seconds)
python workflow/02_rain_per_fix.py      # MSWEP rain per fix and ring      (~3 min)
python workflow/03_p95.py               # P95 of the wet 6-h windows       (~10 min)
python workflow/04_extremes.py          # extreme cells per fix and ring   (~3 min)

python figures/fig01_structure.py
python figures/fig02_profiles.py
python figures/fig03_seasonal_maps.py   # map: writes figures/fig03.png directly
python figures/fig04_land_volume.py
python figures/fig05_06_extremes.py
bash scripts/compilar_figuras.sh        # pgfplots figures: figures/tex/*.pdf, *.png
```

## Figures

| Figure | Script | Drawing | Method |
|---|---|---|---|
| 1 | `figures/fig01_structure.py` | `figures/tex/fig01.tex` | `docs/methods/fig01.md` |
| 2 | `figures/fig02_profiles.py` | `figures/tex/fig02.tex` | `docs/methods/fig02.md` |
| 3 | `figures/fig03_seasonal_maps.py` | matplotlib + cartopy | `docs/methods/fig03.md` |
| 4 | `figures/fig04_land_volume.py` | `figures/tex/fig04_log.tex` | `docs/methods/fig04.md` |
| 5 | `figures/fig05_06_extremes.py` | `figures/tex/fig05.tex` | `docs/methods/fig05.md` |
| 6 | `figures/fig05_06_extremes.py` | `figures/tex/fig06.tex` | `docs/methods/fig06.md` |
| P95 map | – | – | to do |
| 7-10 | – | – | waiting for ERA5 |

## Layout

```
config/            analysis.yaml (all parameters), paths.example.yaml (where the data are)
src/rocloud_rain/  package: functions used by the steps and figures (tested in tests/)
workflow/          numbered steps: read the inputs, write data/ (never draw)
figures/           one script per figure: read data/, write figures/data/ and the figure
figures/tex/       pgfplots drawings and the common style (style.tex)
scripts/           tools outside the analysis: ERA5 download, compilation of figures
docs/methods/      one method card per figure
docs/decisions.md  every analysis decision, with its reason
tests/             pytest, run locally
data/              not versioned: external/ (inputs), interim/, processed/ (outputs)
```

## License

MIT (see `LICENSE`).
