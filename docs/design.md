# Design: vibration trend classification and onset estimation

## Problem
Each case is one machine's vibration amplitude series (4 to 30000 readings over at most 3650 days, sampled unevenly).
We output one of five labels and, for a change, the time it began:
`sustained_rise`, `step_stable`, `spike_recovery`, `no_change` (null onset) or `insufficient_data` (null onset).
Only upward baseline changes count. A drop, drift, or any temporary effect on its own is `no_change`.

## Scoring and how to maximise it
- There are 10 hidden cases, 2 per label, all weighted equally. One case covers rule B and one covers rule C. A case passes only when the label is
  right and, for a change, the onset is within 4 days of the bracket formed by the active readings on either side of the true onset.
  A ±4 day window is wide, so getting the label right matters far more than onset precision.
- The cap is 1.2 s per case, which includes interpreter start-up, and gVisor may be slower. We use the stdlib only and O(n log n + B·R)
  work, where B ≤ 3651 is the number of day bins. The target is under 0.3 s at n = 30000.
- Never crash. Any exception writes `{"label":"no_change","onset_time":null}`, and any onset is clamped to [t0, tN].
- Ties are broken on compressed repo size, so keep main.py compact and ship no test or generator code.

## Signal model inferred from the 8 examples
- Noise is multiplicative (a roughly constant relative spread at every amplitude), so we work in **log(value)**.
- The **inactive floor** is a tight low cluster at about 1–30 % of the active level: 0.03 vs 1.1 (dev-3), 0.07 vs 0.27 (dev-7), 0.024 vs 0.38 (dev-8).
  It can come in long runs (dev-4, dev-5), alternate reading by reading with active values (dev-8, dev-7), or appear as lone drops (dev-1).
  A step can be large too (dev-6 is ×4.5), so the floor-to-active ratio alone cannot separate a floor from a step.
- **Restart transients** are a reading or two lifted 15–50 % that then decay (dev-4 at 29.9 and also at 4.0 without a logged stop, dev-6 at 28.7).
  Low start-up readings also occur (dev-5 at 56.2).
- **Recurring operating levels** switch between plateaus for days (dev-1 alternates about 8.3 and about 10.5 before its rise).
- dev-2 has a clear +9 % step at day 8, but only 7.5 days of readings come before it, so it is `no_change`. The confirmation minimums are
  really enforced and an unconfirmable change falls back to `no_change`.
- dev-3 rises from 0.03 to 1.1, a ×37 jump, and is labelled `insufficient_data` under rule B. That means the low part is floor and the active span is only 5 days.
- **Artifacts we noticed but do not use as signal:** every series ends with a dense burst of about 10 readings in the final hour or so.
  In 4 of the 5 change cases there are also readings with high-precision timestamps placed right around the true onset. Exploiting those timestamps is brittle
  and would not be inferring the trend, so we ignore them. Day-binning neutralises the end burst.

## Algorithm (details in pseudocode.md)
1. **Active detection.** Sort log values and find the largest gap. The low side is the floor if the gap is at least ln 1.6 and either the
   median ratio is at least 8, or some run of low readings has high readings both before and after it in time (interleaving).
   This interleaving test separates the dev-7 floor (×4) from a dev-6 style step (×4.5), whose lower level comes only before the higher one.
2. **Restarts and transients.** A restart is the first active reading after a floor reading, or after a gap of at least 5 days that is
   also at least 5× the median spacing. Readings within 2 days after a restart that differ by at least 15 % from the level of the next 7 days are
   left out of level estimation. They still count as active readings for the rules.
3. **Glitches.** A Hampel test on log values against at most 3+3 neighbours within 3 days. A reading is a glitch when it deviates by more than
   max(6·s, ln 1.5) and no adjacent reading deviates the same way. Glitches are left out of level estimation but still count for rules A and B.
4. **Day levels.** Take the median log value of the kept readings in each calendar-day bin, with weight sqrt(min(n,4)).
   This removes daily cycles and the end burst and copes with uneven density.
5. **Rules A and B** apply to all active readings, glitches included: fewer than 15 readings, or a span under 14 days, gives `insufficient_data`.
6. **Rule C tail.** Find the maximal suffix of non-glitch active readings above
   thr = max(b_ref + max(ln 1.2, 4·s), hi_all + ln 1.12 / 2). Here b_ref is the median of the 14 days before the tail and hi_all is the Q95
   of all earlier day levels, which excludes a return to an earlier high regime. The tail does not count if it starts at a restart.
   C holds when the tail has 2 to 5 readings and last − mid(prev, first) < 7 days. When C holds, drop the tail and run change detection on the rest.
   A confirmed change found there is reported, and otherwise the answer is `insufficient_data`.
7. **Change detection (coarse).** Run a weighted least-squares search over day levels for two-parameter models y = a + c·g, upward only (c > 0):
   a step (g = 1 from bin k on) and a pulse (g = 1 on bins k..m-1, at most 60 bins long, ending at least 3 bins before the end).
   Prefix sums make each fit O(1). Do one Huber reweighting pass and keep its weights. This gives τ0, the first bin of the change.
8. **Features** (log space). From the bins before τ0 take b0 = median, hi0 = Q90 and σ_pre = 1.4826·MAD. From the bins from τ0 on take
   P = Q90 of the 3-bin rolling medians and E = median of the last 25 % of that time span.
   The recovery ratio is ρ = (E − b0)/(P − b0).
9. **Label decision.**
   - The change must be elevated: P − b0 ≥ max(ln 1.12, 2.5·σ_pre) and P − hi0 ≥ ln 1.12 / 2. Otherwise the label is `no_change`.
   - `spike_recovery`: ρ ≤ 0.5, at least 4 readings at or above half-height spanning at least 1.5 days, and no recurrence of that level in
     more than one day bin elsewhere. A recurrence means an operating level, which is `no_change`.
   - Otherwise, take the last half of the post bins. Q25, Q50 and Q75 must all have moved up by at least ln 1.12 against pre, and the
     median by at least 2.5·σ_pre. This quantile shift test protects against operating levels. If it fails, the label is `no_change`.
     If it passes, compare the last third of the post span (L3) with the middle third (L2). The label is `sustained_rise` if
     L3 − L2 ≥ max(ln 1.04, 0.12·(L3 − b0), 3·SE), and `step_stable` otherwise.
10. **Onset by label.**
    - step: ramp-step fit with ramp length r ∈ {0, 0.5, 1, 2, 3, 5, 8, 12, 18, 27, 40} days, using the ramp start.
    - rise: hinge fit y = a + c·(t−τ)₊^p with p ∈ {1, 2}.
    - spike: ramp-step fit on the bins up to the peak.
    The onset time is the midpoint between the last active reading before the onset bin and the first reading in it. An onset in a gap therefore
    lands inside the gap, and the gap is the bracket.
11. **Confirmation minimums.** Check them at the final onset over all active readings: at least 6 strictly before it spanning at least 10 days,
    and at least 7 at or after it spanning at least 14 days. If either fails, the label is `no_change`.

## Edge cases
- No active readings, or n = 4: rule A applies. Every value equal: there is no floor (the gap is 0) and the label is `no_change`.
- A series with no inactivity has no floor, because the largest log gap is below ln 1.6 or fails both floor tests.
- A step across an inactive period works, because floor readings are removed and the transient filter compares against the new level.
- A downward step produces no upward model (c ≤ 0 is rejected), so the label is `no_change`.
- Fewer than 6 day bins: skip change detection and return `no_change` (A and B have already been checked).

## Test plan
1. Run all 8 dev cases with the kit checker (`node examples/reference/checker/main.ts in ref out`) and with
   `grade-local --driver process`. Docker is not available on this VM.
2. Write a synthetic generator **outside the repo** that follows the brief: all five labels, plus floors, gaps, transients, operating levels,
   glitches, daily and weekly cycles, and AR(1) Student-t noise. Use it to check per-label accuracy and onset error, and to tune constants
   only where dev and synthetic results agree.
3. Time an n = 30000, span 3650 input and the smallest inputs, n = 4.
4. Fuzz with random valid inputs: the output must always be valid JSON with an in-range onset and must never raise.

## Open questions and risks
- **Floor vs step:** the ratio of 8 and the interleaving test are inferred from only 8 cases. A floor run that is not interleaved and sits only
  ×3–8 below the active level would be read as a step.
- **The smallest step that counts as a change** is unknown. δ = ln 1.12 is a guess between dev-2 (+9 %, rejected for another reason) and
  dev-4 (+25 %).
- **Long ramp vs sustained rise:** a ramp that ends inside the last third of the post span will be called a rise.
- **Spike vs operating level vs transient:** a one-off flat-topped operating episode of 2 or more days is indistinguishable from a spike.
- **Rule C:** the elevation threshold and the "tail starts at a restart, so not C" choice are interpretations of the brief.
- If the first change fails the minimums we answer `no_change` without looking for a second, later change that could be confirmed.
- Weekly cycles are only absorbed by the thresholds, not modelled.
- The docs count toward the compressed-size tie-break, which only matters on a score tie.
