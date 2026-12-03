# Pseudocode (implement in a single main.py, stdlib only)

All levels are natural-log values. Times are in days. "Active" means not floor.

## Constants
```
FLOOR_GAP = ln 1.6      FLOOR_RATIO = ln 8
RESTART_GAP = 5.0       RESTART_WIN = 2.0      RESTART_DEV = ln 1.15   RESTART_LOW = ln 1.5
GLITCH_K = 3            GLITCH_WIN = 3.0       GLITCH_MIN = ln 1.5     GLITCH_Z = 6
DELTA = ln 1.12         Z = 2.5
C_DELTA = ln 1.2        C_Z = 4
SPIKE_REC = 0.5         SPIKE_N = 4            SPIKE_SPAN = 1.5        PULSE_MAX = 60
RISE_FRAC = 0.12        RISE_MIN = ln 1.04     RISE_Z = 3
RAMPS = [0, .5, 1, 2, 3, 5, 8, 12, 18, 27, 40]
```
Helpers: median, quantile(xs, q) using linear interpolation on the sorted list, and mad(xs) = median(|x − median|).
On an empty input, median/quantile return None and the caller treats that as "feature unavailable → no_change".

## main()
```
in_dir  = env MAKEFUN_INPUT_DIR  or "/input"
out_dir = env MAKEFUN_OUTPUT_DIR or "/output"
for each file f in in_dir ending ".in":
    try:   d = json.loads(read f utf-8); label, onset = solve(d["timestamps"], d["values"])
    except: label, onset = "no_change", None
    if onset is not None: onset = round(min(max(onset, t[0]), t[-1]), 4)   # t from d when it parsed
    write out_dir/<stem>.out : json.dumps({"label": label, "onset_time": onset}) + "\n"
```

## solve(t, v) → (label, onset)
```
x = [ln vi]
act = split_active(x)                              # list of indices, time order
if len(act) < 15 or t[act[-1]] − t[act[0]] < 14: return insufficient_data, None     # rules A, B
s, glitch = flag_glitches(t, x, act)               # glitch: set of indices
rest = find_restarts(t, act)                        # set of indices that are restart readings
keep = [i in act if i not in glitch and not transient(i, t, x, act, rest)]
tail = c_tail(t, x, act, glitch, keep, rest, s)    # None, or the index in act where the C tail starts
if tail is not None:
    cut = t[act[tail]]
    lab, on = detect(t, x, [i in act if t[i] < cut], [i in keep if t[i] < cut])
    return (lab, on) if lab != no_change else (insufficient_data, None)
return detect(t, x, act, keep)
```

## split_active(x) → act
```
ys = sorted(x); find j maximising ys[j+1] − ys[j]   (if n < 2 → all active)
if gap < FLOOR_GAP: return all indices
lo = {i : x[i] ≤ ys[j]}; hi = others
if median(x over hi) − median(x over lo) ≥ FLOOR_RATIO: floor = lo
else: in time order, split into maximal runs of lo readings; floor = lo if any run has a hi reading
      before it AND a hi reading after it, else floor = ∅        # a lower level that only comes first is a step, not floor
return indices not in floor, in time order
```

## flag_glitches(t, x, act) → (s, glitch)
```
for each position p in act: nb = up to GLITCH_K previous and GLITCH_K next act readings with |t − t[act[p]]| ≤ GLITCH_WIN
    if len(nb) ≥ 2: m[p] = median(x over nb); dev[p] = x[act[p]] − m[p]
s = max(0.01, 1.4826 · median(|dev[p]|) over all defined p)
glitch = { act[p] : |dev[p]| > max(GLITCH_Z·s, GLITCH_MIN)
           and for both adjacent positions q = p±1 (if they exist): NOT( sign(x[act[q]]−m[p]) == sign(dev[p])
                                                           and |x[act[q]] − m[p]| > |dev[p]|/2 ) }
```

## find_restarts(t, act) → set
```
sp = median spacing between consecutive act readings
restart = { act[p] : p > 0 and ( there is a floor reading between act[p−1] and act[p]
                                 or t[act[p]] − t[act[p−1]] ≥ max(RESTART_GAP, 5·sp) ) }
```

## transient(i, ...) → bool
```
r = the latest restart reading with t[r] ≤ t[i]; if none or t[i] − t[r] > RESTART_WIN: return False
ref = x of non-glitch act readings with t in (t[r]+RESTART_WIN, t[r]+RESTART_WIN+7]
if len(ref) < 3: return False
d = x[i] − median(ref)
return d > RESTART_DEV or d < −RESTART_LOW
```

## day_levels(t, x, idx) → D
```
bins keyed by floor(t[i]) for i in idx (time order). Per bin: y = median of x, w = sqrt(min(count, 4)),
tm = median of t, first = min t in the bin.
D = arrays (tm, y, w, first), B = len, sorted by bin key.
```

## Prefix sums and fit2
Scale time as u = (tm − tm[0]) / U with U = max(tm[−1] − tm[0], 1). Ramp lengths and τ use the same scale.
Using weights w, build prefix arrays over the bins: W, T, T2, T3, T4, Y, TY, T2Y, YY
(sums of w, w·u, w·u², w·u³, w·u⁴, w·y, w·u·y, w·u²·y, w·y²). R(A, i, j) = A[j] − A[i].
```
fit2(S1, S2, Sgy):  S0 = W[B], Sy = Y[B]
    det = S0·S2 − S1²; if det ≤ 1e−12·max(S0·S2, 1e−300): return None
    c = (S0·Sgy − S1·Sy)/det;  if c ≤ 0: return None                   # upward only
    a = (Sy − c·S1)/S0;  return (YY[B] − a·Sy − c·Sgy, a, c)
g-sums for model family with start bin k (τ = u[k]):
  step     : i2 = k                       S1 = S2 = R(W,k,B),  Sgy = R(Y,k,B)
  pulse k..m: S1 = S2 = R(W,k,m), Sgy = R(Y,k,m)
  ramp r>0 : ρ = r/U; i2 = first bin with u ≥ τ+ρ; ramp part [k,i2), plateau [i2,B)
             S1  = (R(T,k,i2) − τ·R(W,k,i2))/ρ + R(W,i2,B)
             S2  = (R(T2,k,i2) − 2τR(T,k,i2) + τ²R(W,k,i2))/ρ² + R(W,i2,B)
             Sgy = (R(TY,k,i2) − τ·R(Y,k,i2))/ρ + R(Y,i2,B)
  hinge p=1: S1 = R(T,k,B) − τR(W,k,B);  S2 = R(T2,k,B) − 2τR(T,k,B) + τ²R(W,k,B);  Sgy = R(TY,k,B) − τR(Y,k,B)
  hinge p=2: S1 = R(T2) − 2τR(T) + τ²R(W);  S2 = R(T4) − 4τR(T3) + 6τ²R(T2) − 4τ³R(T) + τ⁴R(W)
             Sgy = R(T2Y) − 2τR(TY) + τ²R(Y)            (all ranges k..B)
residual of bin j for a fitted model = y[j] − a − c·g(u[j])
```
When fitting on a prefix D[0:L] (spike onset), build the prefix sums over those L bins only.

## detect(t, x, act, keep) → (label, onset)
```
D = day_levels(t, x, keep); if D.B < 6: return no_change, None
# coarse search, two passes (the second uses Huber weights)
best = min SSE over: step k for k in [3, B−3]; pulse (k,m) for k ≥ 3, 2 ≤ m−k ≤ PULSE_MAX, m ≤ B−3
σr = 1.4826·median|residuals of best|; w[j] *= min(1, 2σr/|res_j|) (skip if σr = 0); rebuild prefix sums; redo search
k0 = start bin of best;   pre = y[0:k0];  post = y[k0:B]
b0 = median(pre); hi0 = quantile(pre, .9); σp = max(0.01, 1.4826·mad(pre))
sm = 3-bin rolling median of y (window j−1..j+1, clipped); P = quantile(sm[k0:B], .9)
Tq = tm[k0] + 0.75·(tm[B−1] − tm[k0]); E = median(y[j] for j ≥ k0 with tm[j] ≥ Tq)
if P − b0 < max(DELTA, Z·σp) or P − hi0 < DELTA/2: return no_change, None
ρ = (E − b0)/(P − b0); half = b0 + 0.5·(P − b0)
if ρ ≤ SPIKE_REC:
    el = [i in keep : t[i] ≥ first[k0] and x[i] ≥ half]
    rec = count of bins j outside [k0, last bin holding an el reading] with y[j] ≥ b0 + 0.6(P − b0)
    if len(el) < SPIKE_N or t[el[−1]] − t[el[0]] < SPIKE_SPAN or rec > 1: return no_change, None
    kp = argmax sm[k0:B] (absolute index); k = ramp_step_onset(D[0:kp+1]); label = spike_recovery
else:
    ph = [y[j] : j ≥ k0, tm[j] ≥ tm[k0] + 0.5(tm[B−1] − tm[k0])]
    for q in (.25, .5, .75): require quantile(ph,q) − quantile(pre,q) ≥ DELTA else return no_change, None
    require median(ph) − b0 ≥ Z·σp else return no_change, None
    L = tm[B−1] − tm[k0]; mid = y in [tm[k0]+L/3, tm[k0]+2L/3); last = y in [tm[k0]+2L/3, end]
    if len(mid) < 2 or len(last) < 2: rise = False
    else: L2, L3 = median(mid), median(last)
          σd = max(0.01, 1.4826·median|y[j] − sm[j]|); SE = 2·σd·sqrt(1/len(mid) + 1/len(last))   # ×2 for correlation
          rise = L3 − L2 ≥ max(RISE_MIN, RISE_FRAC·(L3 − b0), RISE_Z·SE)
    if rise: k = hinge_onset(D); label = sustained_rise
    else:    k = ramp_step_onset(D); label = step_stable
onset = bin_to_time(k, D, t, act)
if not minima_ok(t, act, onset): return no_change, None
return label, onset
```

## ramp_step_onset(D) → k
```
for k in [3, B−1] (need ≥ 3 bins before), for each r in RAMPS (index j): f = fit2(ramp or step sums)
choose argmin of SSE·(1 + 0.005·j)            # slight preference for short ramps
return k     (fallback: if nothing fits, return the coarse k0)
```

## hinge_onset(D) → k
```
for k in [3, B−3], p in {1, 2}: f = fit2(hinge sums); return argmin SSE k (fallback k0)
```

## bin_to_time(k, D, t, act) → onset
```
tf = D.first[k]; tp = the latest t[i] over i in act with t[i] < tf (glitches included)
return (tp + tf)/2 if tp exists else tf
```

## minima_ok(t, act, τ) → bool
```
before = [t[i] for i in act if t[i] < τ]; after = [t[i] for i in act if t[i] ≥ τ]
return len(before) ≥ 6 and before[−1] − before[0] ≥ 10 and len(after) ≥ 7 and after[−1] − after[0] ≥ 14
```

## c_tail(t, x, act, glitch, keep, rest, s) → position in act or None
```
ng = [i in act if i not in glitch]; if len(ng) < 8: return None
base = [i in keep if t[i] < t[ng[−6]]]                     # excludes the last 6 non-glitch readings
recent = [x[i] for i in base if t[i] ≥ t[base[−1]] − 14]; if len(recent) < 6: recent = last 6 of base
b_ref = median(recent); hi_all = quantile(day-level y of base, .95)
thr = max(b_ref + max(C_DELTA, C_Z·s), hi_all + DELTA/2)
walk p from len(act)−1 down: skip glitch readings; stop at the first non-glitch reading with x < thr
tail = non-glitch readings passed (in time order); k = len(tail)
if k < 2 or k > 5: return None
pf = position of tail[0] in act; if pf == 0: return None
prev = t[act[pf−1]]                                           # full active list, glitches included
if tail[0] in rest: return None                               # a restart transient, not a departure
if t[act[−1]] − (prev + t[tail[0]])/2 ≥ 7: return None
return pf
```

## Complexity
Coarse search: ≤ 3651 steps + ≤ 60·3651 pulses. Ramp: 11·3651. Hinge: 2·3651. All O(1) per evaluation. Glitches: O(n·6).
Target under 0.3 s at n = 30000.
