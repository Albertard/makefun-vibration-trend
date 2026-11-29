# Vibration Trend Classifier

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Albertard/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Albertard/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the make.fun bounty [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).

## What it does

`main.py` (Python 3.13, standard library only) reads one JSON line
`{timestamps, values}` — a vibration time series — and writes one JSON line
`{label, onset_time}` classifying the trend:

- `sustained_rise` — baseline keeps rising through the end
- `step_stable` — persistent higher plateau
- `spike_recovery` — genuine multi-reading, multi-day elevation that recovers
- `no_change` — essentially unchanged
- `insufficient_data` — too few active readings, too short an active span, or a
  clear rise only at the very end with 2–5 elevated readings

## How it works

Classification runs in log10(value) space:

1. **Active / inactive split** — the largest log gap (≥0.15 dex, ≥8 readings on
   each side) separates low inactive-floor readings from active ones, with
   guards so a sharp step or a short-lived spike is never mistaken for a floor.
2. **Rules A/B/C** — fewer than 15 active readings, or an active span under
   14 days, or a tail-only departure with 2–5 elevated readings, all yield
   `insufficient_data`.
3. **Glitch removal** — isolated active readings far from their neighbours are
   excluded from level statistics (their timestamps still count).
4. **Binned profile** — time bins of `max(1, min(14, span/50))` days, per-bin
   medians smoothed over ±2 bins; a noise-adaptive departure threshold
   `D = max(0.06, 3.5 * sigma / sqrt(median bin count))` separates real
   departures from heavy-tail / cyclic noise.
5. **Segments** — contiguous bins above baseline + D, merged across short gaps;
   persisting segments are classified step vs rise (last third above first
   *and* middle third), returning segments are spikes (with a restart-transient
   and earlier-high-regime filter), tail segments follow rule C.
6. **Short-spike cluster detector** — raw-reading runs above the threshold
   (≥2 readings on ≥2 days) catch spikes too brief for the binned profile.
7. **Onset** — midpoint crossing for steps, departure-threshold crossing for
   rises, departure crossing before the peak for spikes.

Fast: ~0.3 s for n=30000 (cap 1.2 s/case), deterministic (identical bytes on
repeat runs).

## Local score

8/8 public examples with the official scorer (score 100).
