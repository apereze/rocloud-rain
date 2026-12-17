# Figures

One script per figure (`figNN_name.py`). It reads `data/processed/`, writes the
small tables that pgfplots draws to `figures/data/figNN_*.csv`, and the drawing
lives in `figures/tex/figNN.tex`. All `.tex` files load the common style
`figures/tex/style.tex` (fonts, category and basin colours, widths of one and
two columns), defined before the first figure.

Calculations end in Python; pgfplots only draws. Compile with
`bash scripts/compilar_figuras.sh [figNN]`: PDF for the journal and a 600 dpi
PNG for the Word draft, both in `figures/tex/` (not versioned). Every figure has its method
card in `docs/methods/figNN.md`.
