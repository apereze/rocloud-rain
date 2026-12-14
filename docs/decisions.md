# Decisions

Every choice that changes a number of the article, with its date, the reason
and, where it applies, its measured effect against the previous version
(the draft of 2026, computed with ROCLOUD 2.3 and MSWEP V2.8 3-hourly).
Pending decisions are marked "TO DECIDE" in `config/analysis.yaml`.

## D001. A repository of its own (2026-12-14)

The analysis code of the draft lived in notebooks and scripts without a common
configuration: four definitions of region R1, category limits in km/h that
differ between figures, hard-coded paths and about twenty thousand
intermediate CSV files. `rocloud-rain` replaces it; the old code is kept only
as a reference and is not copied. Private until the article is submitted;
MIT license as `rocloud`.

## D002. One configuration file (2026-12-14)

All parameters (period, months, domain, categories in kt, regions, rings,
thresholds) live in `config/analysis.yaml` and are checked on load
(`rocloud_rain.config.check_config`). Categories are [lower, upper) intervals
in knots: TD < 34, TS 34-63, H1-2 64-95, H3-5 >= 96.
