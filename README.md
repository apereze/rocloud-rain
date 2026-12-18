# rocloud-rain

Analysis code for the article *Influence of Tropical Cyclone Size on Rainfall
Distribution and Extremes in Middle Americas* (Perez-Estrada, Farfán,
Appendini, Jaramillo-Moreno and Dominguez, in preparation).

Every figure of the article is produced by one script from data computed by a
numbered workflow, with all parameters in `config/analysis.yaml` and its method
written in `docs/methods/`. The repository is private until the article is
submitted.

> **Status:** workflow steps 01-04 and Figures 1-6 done; Figure 7 and the code
> of steps 05-06 and Figures 8-10 ready, waiting for the ERA5 downloads.

## Data

None of the data is versioned. Every input lives in `data/external/`, so that
`config/paths.example.yaml` works unchanged on every computer
(`cp config/paths.example.yaml config/paths.yaml`). Small inputs are copied
there; large ones, kept on a data disk, enter as symbolic links:

```
data/external/
├── rocloud/        NA_TCSize_1998_2025.dat, EP_TCSize_1998_2025.dat
├── ibtracs/        IBTrACS.NA.v04r01.nc, IBTrACS.EP.v04r01.nc
├── naturalearth/   ne_10m_admin_0_countries.shp (+ .shx .dbf .prj .cpg)
├── mswep_6h  ->    folder with mswep_v3_6h_1998.nc ... mswep_v3_6h_2025.nc
├── era5      ->    folder written by scripts/descargar_era5.py (1 degree)
├── era5_vert025 -> q and omega at 0.25 degree, one folder per region (R1-R4)
└── glorys    ->    folder with the GLORYS12 mixed layer depth
```

| Input | Version | Where to get it |
|---|---|---|
| ROCLOUD database | 3.0.0 | Mendeley Data, doi:10.17632/5bpzbwhynd.3 (software: Zenodo doi:10.5281/zenodo.25255323) |
| IBTrACS | v04r01, basins NA and EP | NOAA NCEI, doi:10.25921/82ty-9e16 |
| Natural Earth | 10m cultural, admin 0 countries | naturalearthdata.com |
| MSWEP | V3.16, 6-h accumulations May-November 1998-2025, built from the hourly product | GloH2O (registration) |
| ERA5 | 1998-2025, 0-40N 140-55W, 1 degree | `python scripts/descargar_era5.py --root data/external/era5 ...` (Copernicus CDS) |
| GLORYS12V1 | daily mixed layer depth (mlotst), reanalysis, 1993-2024 | Copernicus Marine, cmems_mod_glo_phy_my_0.083deg_P1D-m |

The coastlines of the maps come from cartopy (Natural Earth 50m, downloaded on
first use). The log of step 01 (`data/processed/01_select_fixes.log`) records
the SHA-256 of the ROCLOUD files, so that results can be tied to the exact
release.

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
python scripts/avance_era5.py           # progress of the ERA5 downloads (--watch 10)
python scripts/regiones_impacto.py      # regions R1-R4 by land impact (D028)
python scripts/fechas_era5_regiones.py  # days and areas of the 0.25-degree download
python workflow/05_environment.py       # ERA5 composites by region (Figs. 8-9)
python workflow/06_mld.py               # GLORYS pre-storm MLD anomaly (Fig. 10)

bash scripts/hacer_figuras.sh           # every figure -> article/v5/ (~2 min)
```

`scripts/hacer_figuras.sh` runs the scripts of `figures/` and then
`scripts/compilar_figuras.sh`. One figure: `python figures/fig01_structure.py`
and `bash scripts/compilar_figuras.sh fig01`.

Where the outputs go (`output` in `config/analysis.yaml`, none versioned):

```
article/v5/          final figures of the manuscript: figNN.pdf (journal), figNN.png (Word)
article/v5/extra/    sensitivity versions (fig04_linear, fig05_land, fig06_land)
article/v5/notes/    numbers of each figure for the text and the captions
docs/results/        numbers chosen for the discussion, with their sources (versioned)
build/figdata/       tables and .tex fragments drawn by pgfplots
build/tex/           LaTeX auxiliary files (.aux, .log)
build/diag/          diagnostics that are not figures of the paper
```

## Figures

| Figure | Script | Drawing | Method |
|---|---|---|---|
| 1 | `figures/fig01_structure.py` | `figures/tex/fig01.tex` | `docs/methods/fig01.md` |
| 2 | `figures/fig02_profiles.py` | `figures/tex/fig02.tex` | `docs/methods/fig02.md` |
| 3 | `figures/fig03_seasonal_maps.py` | matplotlib + cartopy | `docs/methods/fig03.md` |
| 4 | `figures/fig04_land_volume.py` | `figures/tex/fig04.tex` | `docs/methods/fig04.md` |
| 5 | `figures/fig05_06_extremes.py` | `figures/tex/fig05.tex` | `docs/methods/fig05.md` |
| 6 | `figures/fig05_06_extremes.py` | `figures/tex/fig06.tex` | `docs/methods/fig06.md` |
| P95 map | `figures/fig_p95_map.py` | matplotlib + cartopy | `docs/methods/fig_p95.md` |
| 7 | `figures/fig07_trends.py` | matplotlib + cartopy | `docs/methods/fig07.md` |
| 8, 9 | `figures/fig08_09_environment.py` | matplotlib + cartopy | `docs/methods/fig08_09.md` |
| 10 | `figures/fig10_mld.py` | matplotlib + cartopy | `docs/methods/fig10.md` |

## Layout

```
config/            analysis.yaml (all parameters), paths.example.yaml (where the data are)
src/rocloud_rain/  package: functions used by the steps and figures (tested in tests/)
workflow/          numbered steps: read the inputs, write data/ (never draw)
figures/           one script per figure: read data/, write build/figdata/ or the map
figures/tex/       pgfplots drawings and the common style (style.tex)
scripts/           tools outside the analysis: ERA5 download, making and compiling figures
docs/methods/      one method card per figure
docs/decisions.md  every analysis decision, with its reason
tests/             pytest, run locally
data/              not versioned: external/ (inputs), interim/, processed/ (outputs)
article/, build/   not versioned: figures and intermediate files (rebuilt from data/)
```

## License

MIT (see `LICENSE`).
