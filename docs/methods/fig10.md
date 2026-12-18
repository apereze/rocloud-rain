# Figure 10. Pre-storm mixed layer depth anomaly in R1-R4

## Question

Is the upper ocean of each region deeper or shallower than usual before the
TCs arrive (section 3.3)?

## Data

GLORYS12V1 reanalysis (GLOBAL_MULTIYEAR_PHY_001_030), daily mixed layer depth
`mlotst`, 1/12 degree, file `BR_GLORYS_mlotst_1993_2024.nc` (10-30 N, 135-65 W,
prepared by Alejandro; D023).

## Sample

`environment.fixes: usable` with the centre in a box and the pre-storm day in
1998-2024 (fixes of 2025 are outside the file).

## Method

1. Pre-storm day: day of the fix minus 48 h (`pre_storm_hours`); the deepening
   of the mixed layer by the storm's own mixing is left out.
2. Climatology: mean MLD of each calendar month over 1998-2024.
3. Anomaly of each fix = MLD of its pre-storm day - climatology of that month;
   composite mean over the fixes of the region (map: box + 5 degrees).
4. Notes: anomaly averaged in the box, mean over the fixes with a 95 %
   interval resampling storms, and the share of fixes with a positive anomaly.

## Parameters

`environment` (fixes, pre_storm_hours, map_buffer_deg, mld_years,
glorys_file), `regions`, `statistics`.

## Units and normalisation

Metres; positive = deeper than the monthly climatology. Colour bar -6 to 6 m
as the draft.

## Uncertainty and sample size

Intervals and counts in the notes.

## Limitations

Monthly climatology: within a month the MLD drifts (shoaling in early summer,
deepening in autumn), so the day of the month adds noise. MLD is a proxy of
the heat available; ocean heat content would be a direct measure.

## Style

Panel labels "(a)"-"(d)" in the titles with the number of fixes; land on top;
inset in the corner with the least ocean.

## Sensitivity

`python workflow/06_mld.py --pre-hours 0` and `python figures/fig10_mld.py
--pre-hours 0`: MLD on the day of the fix, as the draft (to article/v5/extra/).
Result: on the day of the fix the anomalies are positive (R1 +0.4, R2 +4.2,
R3 +1.4, R4 +2.1 m), two days before they are not distinguishable from zero;
the mixed layer deepens by +0.8 to +2.2 m between both days in every region
(intervals above zero, notes): the positive anomalies of the draft were the
storms' own mixing.

## Text to check

The draft took the MLD at the time of the fix (so it included the deepening
by the storm); regions chosen by trends (now by land impact, D028); climatology
1993-2024. With the draft regions the pre-storm anomalies were near zero in R1-R3
(+0.7, 0.0, -0.4 m, intervals including 0) and -2.1 m in the old R4. Reference
of GLORYS: ask Alejandro (marked in the draft) and acknowledge him.

## Reproduce

```bash
python workflow/06_mld.py
python figures/fig10_mld.py
```

## Caption

Figure 10. Composite anomaly of the mixed layer depth (GLORYS12V1) two days
before the TCs whose centre lies in (a) R1, (b) R2, (c) R3 and (d) R4, with
respect to the monthly climatology 1998-2024 (m). Positive: deeper mixed
layer. Boxes: regions; insets: location.

## History

D023, D025, D027, D028.
