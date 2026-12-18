# Figure 6. Distance of the extreme events from the centre

## Question

How far from the centre the extreme 6-h rain events fall, by basin, and how
each intensity category contributes (section 3.2).

## Data and sample

As Figure 5 (steps 03 and 04), all fixes and quadrants (D016); all cells
(`fig06.tex`, D019), cells over land as sensitivity (`fig06_land.tex`).

## Method

Histogram: % of the extreme events of each basin per 100-km bin of distance
(from the 50-km rings of step 04), stacked by category; the bars of a panel
add up to 100 %. Box: distances of all extreme events of the basin (ring
centres, 50 km resolution): box = quartiles, line = median, whiskers = 5th
and 95th percentiles, red circle = mean. Same y axis in both panels; x axis up
to 1600 km (`extremes.hist_max_km`).

## Parameters

`extremes.hist_bin_km` 100; as Figure 5.

## Units and normalisation

% of the extreme events of each basin; distance in km.

## Uncertainty and sample size

Median, mean, quartiles and 5-95 % range per basin, and the share within 200
km with bootstrap intervals, in `article/v5/notes/fig05_06_notes.txt`.

## Limitations

Distances are known to the 50-km ring (+-25 km). As Figure 5.

## Reproduce

```bash
python figures/fig05_06_extremes.py
bash scripts/compilar_figuras.sh fig06 fig06_land
```

## Caption

Figure 6. Distance from the TC centre of the extreme 6-h rain events inside the
ROCLOUD footprint in (a) the North Atlantic and (b) the eastern North Pacific
(May-November 1998-2025): % of the events of each basin per 100-km bin,
stacked by intensity category. Boxes below: quartiles and median of the
distances, whiskers at the 5th and 95th percentiles, red circle the mean.

## History

D016, D018, D019.
