# Figures

This folder holds only code: one script per figure (`figNN_name.py`) and the
pgfplots drawings in `tex/`. Nothing is written here.

- A script reads `data/` and writes the small tables that pgfplots draws to
  `build/figdata/` and the numbers for the text to `article/v5/notes/`.
- The drawing lives in `tex/figNN.tex`; every `.tex` loads the common style
  `tex/style.tex` (fonts, category and basin colours, widths of one and two
  columns). Calculations end in Python; pgfplots only draws.
- `bash scripts/compilar_figuras.sh [figNN]` compiles them: PDF for the journal
  and a 600 dpi PNG for the Word draft in `article/v5/` (sensitivity versions,
  `output.extra_figures`, in `article/v5/extra/`); the LaTeX auxiliary files go
  to `build/tex/`.
- Maps (Fig. 3, P95 map) are drawn with matplotlib and cartopy, using the
  helpers of the draft (`rocloud_rain.maps`: `configurar_mapa`, `crear_colormap`),
  and are written directly to `article/v5/`.
- `bash scripts/hacer_figuras.sh` does all of it.

Every figure has its method card in `docs/methods/figNN.md`. Folders are set in
`output` of `config/analysis.yaml`.
