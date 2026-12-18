"""Descarga mensual de ERA5 desde el CDS, un GRIB por grupo y mes.

Esquema (igual que AITCHazard_Mexico, bloque 1):
  {root}/{YYYY}/{MM}/{grupo}.grib            horario (--hours)
  {root}/monthly/{YYYY}/{grupo}.grib         medias mensuales (--monthly), una por año
  - una petición CDS por (año, mes, grupo); días x horas es producto cruzado
  - escritura a .tmp y rename atómico: un archivo final siempre está completo
  - si el archivo existe se salta: relanzar es seguro
  - validación opcional del número de mensajes GRIB antes del rename

Grupos de rocloud-rain (Figs 8-10):
  sst   temperatura superficial del mar
  wind  u y v en 850 y 200 hPa: cizalladura en el anillo de 200-800 km
  vert  q y omega en 10 niveles: cortes verticales
  vert_full  q y omega en 12 niveles (hasta 100 hPa, como el borrador): cortes a
             0.25 grados solo en las fechas con ciclones de cada región

Requisitos:
  conda install -c conda-forge "cdsapi>=0.7.7" eccodes   # eccodes solo para --validate
  ~/.cdsapirc con url y key (ver https://cds.climate.copernicus.eu/how-to-api)
  licencia aceptada en la página de cada dataset (y de sus medias mensuales)

Solo algunos días (--dates archivo.txt, una fecha AAAA-MM-DD por línea): una
petición por mes con los días de la lista; así se bajan q y omega a 0.25 grados
solo en las fechas con ciclones en cada región (scripts/fechas_era5_regiones.py).

Uso (rocloud-rain, todo el dominio a 1 grado, mayo-noviembre 1998-2025):
  python scripts/descargar_era5.py --root /mnt/d/ERA5_rocloud_rain --years 1998 2025 \
      --months 5 11 --hours 0 6 12 18 --grid 1 1 --area 40 -140 0 -55 --dry-run
  python scripts/descargar_era5.py --root /mnt/d/ERA5_rocloud_rain --years 1998 2025 \
      --months 5 11 --grid 1 1 --area 40 -140 0 -55 --monthly --validate
"""

from __future__ import annotations

import argparse
import calendar
import datetime as dt
from pathlib import Path

# Grupos: nombre -> (dataset CDS, variables CDS, niveles de presión o None).
# Editar aquí según el estudio; un grupo por archivo.
GROUPS = {
    "sst": (
        "reanalysis-era5-single-levels",
        ["sea_surface_temperature"],
        None,
    ),
    "wind": (
        "reanalysis-era5-pressure-levels",
        ["u_component_of_wind", "v_component_of_wind"],
        [850, 200],
    ),
    "vert": (
        "reanalysis-era5-pressure-levels",
        ["specific_humidity", "vertical_velocity"],
        [1000, 925, 850, 700, 600, 500, 400, 300, 250, 200],
    ),
    "vert_full": (
        "reanalysis-era5-pressure-levels",
        ["specific_humidity", "vertical_velocity"],
        [1000, 925, 850, 700, 600, 500, 400, 300, 250, 200, 150, 100],
    ),
}


def build_request(
    year, months, days, hours, variables, levels, grid, area, fmt, monthly
):
    """Petición CDS: un mes de datos horarios, o un año de medias mensuales."""
    req = {
        "product_type": ["monthly_averaged_reanalysis" if monthly else "reanalysis"],
        "variable": variables,
        "year": [f"{year:04d}"],
        "month": [f"{m:02d}" for m in months],
        "time": hours,
        "grid": list(grid),
        "data_format": fmt,
        "download_format": "unarchived",
    }
    if not monthly:
        req["day"] = days
    if levels:
        req["pressure_level"] = [str(lv) for lv in levels]
    if area:
        req["area"] = list(area)  # [N, W, S, E] en grados
    return req


def count_grib_messages(path: Path) -> int:
    """Número de mensajes en un GRIB (requiere eccodes)."""
    import eccodes

    with open(path, "rb") as f:
        return eccodes.codes_count_in_file(f)


def read_dates(path) -> dict[tuple[int, int], list[str]]:
    """{(año, mes): [días]} de un archivo con una fecha AAAA-MM-DD por línea."""
    out: dict[tuple[int, int], set[str]] = {}
    for line in Path(path).read_text(encoding="utf-8").split():
        d = dt.date.fromisoformat(line.strip())
        out.setdefault((d.year, d.month), set()).add(f"{d.day:02d}")
    return {k: sorted(v) for k, v in sorted(out.items())}


def jobs(a):
    """(año, meses, días, horas, destino) de cada petición."""
    if a.dates:
        hours = [f"{h:02d}:00" for h in a.hours]
        for (year, month), days in read_dates(a.dates).items():
            yield year, [month], days, hours, Path(
                a.root
            ) / f"{year:04d}" / f"{month:02d}"
        return
    months = list(range(a.months[0], a.months[1] + 1))
    for year in range(a.years[0], a.years[1] + 1):
        if a.monthly:  # un archivo por año con los meses pedidos
            yield year, months, None, ["00:00"], Path(
                a.root
            ) / "monthly" / f"{year:04d}"
            continue
        for month in months:
            ndays = calendar.monthrange(year, month)[1]
            days = [f"{d:02d}" for d in range(1, ndays + 1)]
            hours = [f"{h:02d}:00" for h in a.hours]
            yield year, [month], days, hours, Path(
                a.root
            ) / f"{year:04d}" / f"{month:02d}"


def main(a) -> None:
    client = None
    if not a.dry_run:
        import cdsapi  # solo hace falta al descargar

        client = cdsapi.Client()

    for year, months, days, hours, folder in jobs(a):
        for group in a.groups:
            dataset, variables, levels = GROUPS[group]
            if a.monthly:
                dataset += "-monthly-means"
            target = folder / f"{group}.grib"
            label = f"{year}-{months[0]:02d}" + (
                f"..{months[-1]:02d}" if a.monthly else ""
            )
            if target.exists():
                print(f"{label} {group}: existe, se salta")
                continue
            n_steps = len(months) if a.monthly else len(days) * len(hours)
            n_fields = len(variables) * n_steps * max(len(levels or []), 1)
            print(f"{label} {group}: {n_fields} campos -> {target}", flush=True)
            if a.dry_run:
                continue
            req = build_request(
                year,
                months,
                days,
                hours,
                variables,
                levels,
                a.grid,
                a.area,
                "grib",
                a.monthly,
            )
            target.parent.mkdir(parents=True, exist_ok=True)
            tmp = target.with_suffix(".grib.tmp")
            t0 = dt.datetime.now()
            client.retrieve(dataset, req, str(tmp))
            if a.validate:
                n = count_grib_messages(tmp)
                if n != n_fields:  # no se renombra: el siguiente intento lo repite
                    print(
                        f"  ERROR: {n} mensajes, se esperaban {n_fields}; queda {tmp}"
                    )
                    continue
            tmp.rename(target)  # atómico dentro del mismo sistema de archivos
            print(f"  listo en {dt.datetime.now() - t0}", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--root", required=True, help="directorio raíz de salida")
    p.add_argument("--years", type=int, nargs=2, metavar=("INI", "FIN"))
    p.add_argument(
        "--dates", help="archivo con fechas AAAA-MM-DD (en lugar de --years)"
    )
    p.add_argument(
        "--months", type=int, nargs=2, default=[1, 12], metavar=("INI", "FIN")
    )
    p.add_argument("--hours", type=int, nargs="+", default=list(range(24)))
    p.add_argument("--groups", nargs="+", default=list(GROUPS), choices=list(GROUPS))
    p.add_argument("--grid", type=float, nargs=2, default=[0.25, 0.25])
    p.add_argument(
        "--area", type=float, nargs=4, default=None, metavar=("N", "W", "S", "E")
    )
    p.add_argument(
        "--monthly", action="store_true", help="medias mensuales (climatología)"
    )
    p.add_argument(
        "--validate", action="store_true", help="contar mensajes GRIB antes del rename"
    )
    p.add_argument(
        "--dry-run", action="store_true", help="imprimir peticiones sin descargar"
    )
    args = p.parse_args()
    if not args.dates and not args.years:
        p.error("hace falta --years o --dates")
    if args.dates and args.monthly:
        p.error("--dates no se combina con --monthly")
    main(args)
