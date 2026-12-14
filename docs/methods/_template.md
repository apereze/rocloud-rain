# Figure N. Short title

Card to copy for each figure (`fig01.md`, `fig02.md`, ...). It is the source of
the method paragraph and of the caption in the article; if the article and the
card disagree, the card and the code win and the article is corrected.

## Question

What the figure answers, in one sentence, and which claim of the article rests on it.

## Data

Inputs with version and period (ROCLOUD 3.0.0, MSWEP V3.16 6 h, ...).

## Sample

Fixes and storms used (numbers from the run), basins, period, months, domain
(all or land only), filters (categories, synoptic hours, status, empty quadrants).

## Method

Steps in order, with the equations. Distances, azimuths, areas, time windows.

## Parameters

Keys of `config/analysis.yaml` that the figure uses, with their values.

## Units and normalisation

Units of every axis and colour bar; what each percentage is a percentage of.

## Uncertainty and sample size

How n, spread or confidence intervals are shown.

## Limitations

What the figure cannot show and known caveats.

## Reproduce

```bash
python workflow/NN_step.py
python figures/figNN_name.py
```

## Caption

Draft caption, consistent with the sections above.

## History

Decisions that changed the figure (links to `docs/decisions.md`).
