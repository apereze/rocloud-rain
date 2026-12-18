#!/usr/bin/env bash
# Every figure of the article from the data of the workflow (steps 01-04).
#
#   bash scripts/hacer_figuras.sh
#
# 1. the Python scripts of figures/ compute the tables (build/figdata/), the
#    numbers (article/v5/notes/) and draw the maps (article/v5/);
# 2. scripts/compilar_figuras.sh draws the pgfplots figures (article/v5/).
set -euo pipefail
cd "$(dirname "$0")/.."
for s in figures/fig[0-9]*.py figures/fig_*.py; do
  echo "== $s"
  python "$s" > /dev/null
done
bash scripts/compilar_figuras.sh
echo "figures in $(python -c 'from rocloud_rain.config import load_config, out_dirs; print(out_dirs(load_config())["article"])')"
