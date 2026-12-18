"""Writer of the ROCLOUD .dat format (database_README_v3.txt), for tests only."""

import numpy as np


def fix_line(r) -> str:
    def num(v, w, d):
        v = -9999.0 if v is None or (isinstance(v, float) and np.isnan(v)) else v
        return f"{v:{w}.{d}f}"

    def integer(v, w):
        v = -9999 if v is None or (isinstance(v, float) and np.isnan(v)) else int(v)
        return f"{v:{w}d}"

    t = r["time"]
    source = r["radius_source"] if isinstance(r["radius_source"], str) else "----"
    line = (
        t.strftime("%Y%m%d")
        + "  "
        + t.strftime("%H%M")
        + num(r["lat"], 7, 1)
        + num(r["lon"], 7, 1)
        + integer(r["vmax_kt"], 4)
        + integer(r["pmin_hpa"], 6)
        + "".join(num(r[k], 10, 2) for k in ("r_ne", "r_nw", "r_sw", "r_se", "r_mean"))
        + "".join(num(r[k], 6, 2) for k in ("asymmetry", "dispersion", "solidity"))
        + "".join(
            num(r[k], 10, 2)
            for k in ("rpb_ne", "rpb_nw", "rpb_sw", "rpb_se", "rpb_mean")
        )
        + integer(r["n_quadrants"], 6)
        + f"{source:>6s}"
    )
    return line


def write_dat(df, path) -> None:
    lines = []
    for sid, g in df.groupby("storm_id", sort=True):
        name = g["storm_name"].iloc[0]
        lines.append(f"{sid},{name:>19s},{len(g):>6d},")
        lines += [fix_line(r) for _, r in g.iterrows()]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
