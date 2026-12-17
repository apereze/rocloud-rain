#!/usr/bin/env bash
# Compile the pgfplots figures figures/tex/figNN.tex to PDF and PNG (600 dpi).
#
#   bash scripts/compilar_figuras.sh            # every figure
#   bash scripts/compilar_figuras.sh fig01      # only these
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

cd "$(dirname "$0")/../figures/tex"
if [[ $# -gt 0 ]]; then
  figs=("$@")
else
  mapfile -t figs < <(ls fig[0-9][0-9]*.tex | sed 's/\.tex$//')
fi

for f in "${figs[@]}"; do
  f=${f%.tex}
  printf '%s ... ' "$f"
  if ! "$LUA" -interaction=nonstopmode -halt-on-error "$f.tex" > /dev/null 2>&1; then
    echo "error"
    grep -m1 -A6 '^!' "$f.log" >&2 || tail -n 20 "$f.log" >&2
    exit 1
  fi
  if command -v pdftoppm > /dev/null; then
    pdftoppm -r 600 -png -singlefile "$f.pdf" "$f"
    echo "ok: $f.pdf, $f.png"
  else
    echo "ok: $f.pdf (no pdftoppm: PNG skipped)"
  fi
done
