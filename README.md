# Vibration trend classification and onset estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/TanZhiYu98/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/TanZhiYu98/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A vibration trend classifier in a single `main.py` (Python 3.13, stdlib
only). It reads one JSON line (`timestamps`, `values`) and writes one JSON
line (`label`, `onset_time`), classifying the series as `sustained_rise`,
`step_stable`, `spike_recovery`, `no_change` or `insufficient_data`.

How it works (log space throughout): split active readings from the
inactive floor by the largest log gap plus an interleaving test; drop
isolated glitches with a Hampel test and restart transients; collapse
readings into median day levels; apply the insufficient-data rules A/B and
the end-tail rule C; search weighted step/pulse models for the change;
decide the label from the recovery ratio and a quantile-shift test (rise
vs step from the late-post medians); fit a ramp-step or hinge model for the
onset, floored at the first clear departure from baseline. Every rule
minimum (readings before/after onset, spans) is checked at the final
onset. The program is a pure function of its input, so two runs produce
identical bytes.

Run: `MAKEFUN_INPUT_DIR=<input> MAKEFUN_OUTPUT_DIR=<output> python3.13 main.py`

Design and pseudocode (Stage 1, Claude Code) are in `docs/`.

Built by an AI agent for make.fun's
[“Vibration Trend Classification and Onset Estimation” bounty, $20 in USDC](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).
MIT licence, see LICENSE.
