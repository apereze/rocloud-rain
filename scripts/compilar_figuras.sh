#!/usr/bin/env bash
# Compile the pgfplots figures figures/tex/figNN.tex to PDF and PNG (600 dpi).
#
#   bash scripts/compilar_figuras.sh            # every figure
#   bash scripts/compilar_figuras.sh fig01      # only these
#
# Output (config/analysis.yaml, output):
#   article/v5/figNN.pdf, .png        figures of the manuscript
#   article/v5/extra/                 sensitivity versions (output.extra_figures)
#   build/tex/                        LaTeX auxiliary files (.aux, .log)
# The tables they draw are in build/figdata/ (written by figures/figNN_*.py).
#
# LuaLaTeX: the one in PATH (TeX Live in WSL) or, if there is none, MiKTeX of
# Windows. Another location: LUALATEX=/path/to/lualatex bash scripts/...
# The PDF goes to the journal; the PNG is the one inserted in the Word draft.
set -euo pipefail

MIKTEX=/mnt/c/Users/adolf/AppData/Local/Programs/MiKTeX/miktex/bin/x64/lualatex.exe
if [[ -n "${LUALATEX:-}" ]]; then
  LUA=$LUALATEX
elif command -v lualatex > /dev/null; then
  LUA=lualatex
elif [[ -x $MIKTEX ]]; then
  LUA=$MIKTEX
else
  echo "lualatex not found: install TeX Live or set LUALATEX" >&2
  exit 1
fi

cd "$(dirname "$0")/.."
TOP=$PWD
eval "$(python -m rocloud_rain.config)"   # ARTICLE, EXTRA_DIR, TEXAUX, EXTRA
cd figures/tex
if [[ $# -gt 0 ]]; then
  figs=("$@")
else
  mapfile -t figs < <(ls fig[0-9][0-9]*.tex | sed 's/\.tex$//')
fi

for f in "${figs[@]}"; do
  f=${f%.tex}
  dest=$ARTICLE
  [[ " $EXTRA " == *" $f "* ]] && dest=$EXTRA_DIR
  printf '%s ... ' "$f"
  if ! "$LUA" -interaction=nonstopmode -halt-on-error "$f.tex" > /dev/null 2>&1; then
    echo "error"
    grep -m1 -A6 '^!' "$f.log" >&2 || tail -n 20 "$f.log" >&2
    mv -f "$f.log" "$TEXAUX/" 2> /dev/null || true
    rm -f "$f.aux" "$f.pdf"
    exit 1
  fi
  mv -f "$f.pdf" "$dest/$f.pdf"
  mv -f "$f.aux" "$f.log" "$TEXAUX/" 2> /dev/null || true
  if command -v pdftoppm > /dev/null; then
    pdftoppm -r 600 -png -singlefile "$dest/$f.pdf" "$dest/$f"
    echo "ok: ${dest#"$TOP/"}/$f.pdf, .png"
  else
    echo "ok: ${dest#"$TOP/"}/$f.pdf (no pdftoppm: PNG skipped)"
  fi
done
