[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/uzytry/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08-entry/rank.svg)](https://make.fun/competitions/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/uzytry/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08-entry/reward.svg)](https://make.fun/competitions/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/competitions/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification

Entry for the make.fun bounty
[u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/competitions/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
($20, winner-take-all).

`main.py` (Python 3.13, standard library only, deterministic) reads
irregular vibration series from `MAKEFUN_INPUT_DIR` (default `/input`)
and writes one JSON line per case to `MAKEFUN_OUTPUT_DIR` (default
`/output`):

```json
{"label": "sustained_rise", "onset_time": 42.0869}
```

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`.

## How it works

1. **Floor detection** — low inactive readings are found with an
   iterative median (a reading below 10% of the active level is
   inactive). They never count as a change, but they still count
   toward the active-reading totals for the insufficient-data rules.
2. **Rules A/B** — fewer than 15 active readings, or an active span
   under 14 days, means `insufficient_data`.
3. **Noise scale** — robust σ from the median absolute deviation of
   residuals against a rolling median (window 5).
4. **Glitch filtering** — only isolated readings that are both far
   from the local median (≥2× the local level) *and* rare in value
   space (<3 readings near that value) are dropped. Recurring
   operating levels are never flagged.
5. **Spike first** — a temporary elevation (segment above 60% of the
   peak height, ≥4 readings spanning ≥2 days) that recovers most of
   the way toward the *local* pre-spike level. The local level matters
   for bimodal series whose first-quarter median sits on one
   operating level.
6. **Step second** — best two-sample split by t-statistic on prefix
   means, requiring an abrupt jump (or a finite ramp that completes
   and persists) and a flat tail after the transition. A
   still-rising tail rejects the step in favour of a rise, so a
   decelerating rise is not mistaken for a ramp step.
7. **Rise third** — end level clearly above the start level and still
   rising near the end. The onset comes from a two-line
   least-squares kink search (O(n) via prefix sums), refined by
   back-extrapolating the post-kink line to the baseline band.
8. **Rule C / tail check** — a clear upward departure only at the
   very end, with 2–5 elevated readings and a tail under 7 days,
   means `insufficient_data`; otherwise `no_change`.
9. **Confirmation** — a detected change needs ≥6 active readings
   strictly before the onset spanning ≥10 days and ≥7 at/after the
   onset spanning ≥14 days, or it is reported as
   `insufficient_data`.

Onsets are midpoints between the adjacent active readings that
bracket the transition, inside the checker's ±4-day tolerance.

## Tests

- **8/8** public dev examples pass the official checker
  (`examples/reference/checker/main.ts`).
- **28/28** synthetic cases with known ground truth pass: linear,
  accelerating, two-stage, slow and decelerating rises; abrupt, ramp,
  small, gap-crossing and floor-interrupted steps; clean, partial,
  gap-separated and short spikes; flat, drifting, transient,
  recurring-level and heavy-noise no-change; insufficient-data rules
  A, B and C; step-down and single-glitch no-change.
- **Performance**: ~0.9 s per 30,000-reading case on this VM (cap
  1.2 s), O(n log n) worst case, deterministic (two runs are
  byte-identical).

## Run it

```sh
MAKEFUN_INPUT_DIR=/path/to/in MAKEFUN_OUTPUT_DIR=/path/to/out python3 main.py
```

No dependencies, no network, no randomness.
