"""Figure 1: quadrant radii and structure metrics by intensity category and basin.

    python figures/fig01_structure.py

Reads   data/processed/fixes.csv (step 01), config/analysis.yaml
Writes  build/figdata/fig01_box_{radii,metrics}_{CAT}.csv  box statistics
        build/figdata/fig01_out_{radii,metrics}_{CAT}.csv  outliers drawn as marks
        build/figdata/fig01_labels.tex                      sample sizes for the titles
        article/v5/notes/fig01_notes.txt  numbers for text and caption

Sample: fixes with in_sample. Quadrants and fixes as quadrants.main (D016: all
quadrants, cloud or r_out; all fixes). The notes repeat the medians with
quadrants.sensitivity (cloud quadrants only, CCCC fixes). Box plots: median,
quartiles, Tukey whiskers (last value within 1.5 IQR), mean as a circle.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from rocloud_rain.config import ROOT, load_config, out_dirs
from rocloud_rain.io import read_flagged_fixes
from rocloud_rain.selection import fix_use, quadrant_use

QUADRANTS = ["ne", "nw", "sw", "se"]  # order of the letters of radius_source
METRICS = ["asymmetry", "dispersion", "solidity"]
BASINS = ["NA", "EP"]
OFFSET = {"NA": -0.18, "EP": 0.18}  # horizontal position of each basin's box
MACRO = {"TD": "TD", "TS": "TS", "H12": "Hmin", "H35": "Hmaj"}  # no digits in TeX
STATS = ("n", "lw", "q1", "med", "q3", "uw", "mean")
YMAX = {"radii": 3000.0, "metrics": 1.5}  # must match the ymax of fig01.tex


def box_stats(values: np.ndarray) -> dict:
    """Median, quartiles (linear), Tukey whiskers, mean and outliers."""
    v = np.sort(values[np.isfinite(values)])
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    iqr = q3 - q1
    inside = v[(v >= q1 - 1.5 * iqr) & (v <= q3 + 1.5 * iqr)]
    return {
        "n": v.size,
        "lw": inside.min(),
        "q1": q1,
        "med": med,
        "q3": q3,
        "uw": inside.max(),
        "mean": v.mean(),
        "outliers": v[(v < inside.min()) | (v > inside.max())],
    }


def long_table(df: pd.DataFrame, mode: str) -> pd.DataFrame:
    """One row per (fix, variable) with row = radii or metrics and x position."""
    use_q = quadrant_use(df, mode)
    use_f = fix_use(df, mode)
    parts = []
    for i, q in enumerate(QUADRANTS):
        sel = df[use_q[:, i]]
        parts.append(
            sel[["basin", "category"]].assign(
                row="radii", var=f"R{q.upper()}", pos=i + 1, value=sel[f"r_{q}"]
            )
        )
    whole = df[use_f]
    for i, m in enumerate(METRICS):
        sel = whole[np.isfinite(whole[m])]
        parts.append(
            sel[["basin", "category"]].assign(
                row="metrics", var=m[0].upper(), pos=i + 1, value=sel[m]
            )
        )
    return pd.concat(parts, ignore_index=True)


def main() -> None:
    cfg = load_config()
    data_dir = ROOT / cfg["paths"].get("data_dir", "data")
    dirs = out_dirs(cfg)
    out, notes_dir = dirs["figdata"], dirs["notes"]

    df = read_flagged_fixes(data_dir / "processed" / "fixes.csv")
    df = df[df["in_sample"]]
    mode, sens = cfg["quadrants"]["main"], cfg["quadrants"]["sensitivity"]
    long = long_table(df, mode)
    long_sens = long_table(df, sens)
    use_f = fix_use(df, mode)

    labels, notes = [], []
    for cat in cfg["categories_kt"]:
        sub = df[df["category"] == cat]
        for basin in BASINS:
            n_all = int((sub["basin"] == basin).sum())
            n_cccc = int(((sub["basin"] == basin) & use_f[df["category"] == cat]).sum())
            labels.append(f"\\newcommand{{\\n{MACRO[cat]}{basin}}}{{{n_all:,}}}")
            labels.append(f"\\newcommand{{\\nc{MACRO[cat]}{basin}}}{{{n_cccc:,}}}")
            labels.append(f"\\newcommand{{\\above{MACRO[cat]}{basin}}}{{0}}")
        for row in ("radii", "metrics"):
            box, outl = [], []
            for basin in BASINS:  # NA rows first, then EP (fig01.tex relies on it)
                sel = long[(long["category"] == cat) & (long["row"] == row)]
                sel = sel[sel["basin"] == basin]
                for (pos, var), g in sel.groupby(["pos", "var"]):
                    s = box_stats(g["value"].to_numpy(float))
                    x = pos + OFFSET[basin]
                    shown = s["outliers"][s["outliers"] <= YMAX[row]]
                    clipped = s["outliers"].size - shown.size
                    box.append(
                        {"basin": basin, "var": var, "x": x}
                        | {
                            k: s[k]
                            for k in ("n", "lw", "q1", "med", "q3", "uw", "mean")
                        }
                        | {"clipped": clipped}
                    )
                    outl += [{"basin": basin, "x": x, "value": v} for v in shown]
                    g2 = long_sens[
                        (long_sens["category"] == cat)
                        & (long_sens["basin"] == basin)
                        & (long_sens["var"] == var)
                    ]["value"]
                    notes.append(
                        f"{cat:4s} {basin} {var:3s} n={s['n']:5d} med={s['med']:8.2f} "
                        f"IQR=[{s['q1']:.2f}, {s['q3']:.2f}] mean={s['mean']:.2f} "
                        f"outliers={s['outliers'].size} above_axis={clipped} | "
                        f"{sens}: n={g2.size} med={g2.median():.2f}"
                    )
            if row == "metrics":
                for basin in BASINS:
                    k = sum(b["clipped"] for b in box if b["basin"] == basin)
                    labels.append(
                        f"\\renewcommand{{\\above{MACRO[cat]}{basin}}}{{{k}}}"
                    )
            pd.DataFrame(box).to_csv(
                out / f"fig01_box_{row}_{cat}.csv", index=False, float_format="%.4f"
            )
            pd.DataFrame(outl, columns=["basin", "x", "value"]).to_csv(
                out / f"fig01_out_{row}_{cat}.csv", index=False, float_format="%.4f"
            )

    (out / "fig01_labels.tex").write_text("\n".join(labels) + "\n", encoding="utf-8")
    (notes_dir / "fig01_notes.txt").write_text(
        "\n".join(notes) + "\n", encoding="utf-8"
    )
    print("\n".join(notes))


if __name__ == "__main__":
    main()
