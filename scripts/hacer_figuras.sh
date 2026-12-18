#!/usr/bin/env bash
# Every figure of the article from the data of the workflow (steps 01-04).
#
#   bash scripts/hacer_figuras.sh
#
# 1. the Python scripts of figures/ compute the tables (build/figdata/), the
#    numbers (article/v5/notes/) and draw the maps (article/v5/); a script whose
#    inputs are not ready (Figs. 8-10 need steps 05-06) is reported and skipped;
# 2. scripts/compilar_figuras.sh draws the pgfplots figures (article/v5/).
set -euo pipefail
cd "$(dirname "$0")/.."
failed=()
for s in figures/fig[0-9]*.py figures/fig_*.py; do
  echo "== $s"
  if ! python "$s" > /dev/null 2> /tmp/hacer_figuras.err; then
    echo "   FAILED (inputs of steps 05-06 not ready?):"
    tail -n 3 /tmp/hacer_figuras.err | sed 's/^/   /'
    failed+=("$s")
  fi
done
bash scripts/compilar_figuras.sh
echo "figures in $(python -c 'from rocloud_rain.config import load_config, out_dirs; print(out_dirs(load_config())["article"])')"
if [[ ${#failed[@]} -gt 0 ]]; then
  echo "not made: ${failed[*]}"
  exit 1
fi
