#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file ({timestamps, values}), writes one JSON
line per .out file ({label, onset_time}). Python 3.13 stdlib only.
Implements the design/pseudocode in docs/ (log-space levels, day bins,
weighted step/pulse search, shape-specific onset fits, rules A/B/C).
"""
import bisect
import json
import math
import os
import sys

LN = math.log
FLOOR_GAP = LN(1.6)
FLOOR_RATIO = LN(8.0)
RESTART_GAP = 5.0
RESTART_WIN = 2.0
RESTART_DEV = LN(1.15)
RESTART_LOW = LN(1.5)
GLITCH_K = 3
GLITCH_WIN = 3.0
GLITCH_MIN = LN(1.5)
GLITCH_Z = 6.0
DELTA = LN(1.12)
Z = 2.5
C_DELTA = LN(1.2)
C_Z = 4.0
SPIKE_REC = 0.5
SPIKE_N = 4
SPIKE_SPAN = 1.5
PULSE_MAX = 60
RISE_FRAC = 0.05
RISE_MIN = LN(1.04)
RISE_Z = 3.0
RAMPS = (0, 0.5, 1, 2, 3, 5, 8, 12, 18, 27, 40)


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return None
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def quantile(xs, q):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return None
    if n == 1:
        return s[0]
    pos = q * (n - 1)
    lo = int(pos)
    hi = min(lo + 1, n - 1)
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


def mad(xs):
    med = median(xs)
    if med is None:
        return None
    return median([abs(v - med) for v in xs])


# ---------------------------------------------------------------- active split

def split_active(x):
    n = len(x)
    ys = sorted(x)
    if n < 2:
        return list(range(n))
    best_j = 0
    best_gap = ys[1] - ys[0]
    for j in range(1, n - 1):
        g = ys[j + 1] - ys[j]
        if g > best_gap:
            best_gap = g
            best_j = j
    if best_gap < FLOOR_GAP:
        return list(range(n))
    cut = ys[best_j]
    lo = [i for i in range(n) if x[i] <= cut]
    hi = [i for i in range(n) if x[i] > cut]
    if not lo or not hi:
        return list(range(n))
    if median([x[i] for i in hi]) - median([x[i] for i in lo]) >= FLOOR_RATIO:
        floor = set(lo)
    else:
        # interleaving test: a low run counts as floor iff high readings
        # exist both before and after it in time; a lower level that only
        # comes first is a step, not floor
        lo_set = set(lo)
        floor = set()
        seen_hi_before = False
        run = []
        for idx in range(n):
            if idx in lo_set:
                run.append(idx)
            else:
                if run and seen_hi_before:
                    floor.update(run)
                run = []
                seen_hi_before = True
        # a trailing run has no high reading after it: not floor
    return [i for i in range(n) if i not in floor]


# ---------------------------------------------------------------- glitches

def flag_glitches(t, x, act):
    na = len(act)
    dev = [None] * na
    mval = [None] * na
    for p in range(na):
        tp = t[act[p]]
        nb = []
        for q in range(max(0, p - GLITCH_K), min(na, p + GLITCH_K + 1)):
            if q != p and abs(t[act[q]] - tp) <= GLITCH_WIN:
                nb.append(x[act[q]])
        if len(nb) >= 2:
            m = median(nb)
            mval[p] = m
            dev[p] = x[act[p]] - m
    defined = [d for d in dev if d is not None]
    if defined:
        s = max(0.01, 1.4826 * median([abs(d) for d in defined]))
    else:
        s = 0.01
    glitch = set()
    thresh = max(GLITCH_Z * s, GLITCH_MIN)
    for p in range(na):
        d = dev[p]
        if d is None or abs(d) <= thresh:
            continue
        bad = False
        for q in (p - 1, p + 1):
            if 0 <= q < na:
                dq = x[act[q]] - mval[p]
                if (dq > 0) == (d > 0) and abs(dq) > abs(d) / 2:
                    bad = True
                    break
        if not bad:
            glitch.add(act[p])
    return s, glitch


# ---------------------------------------------------------------- restarts

def find_restarts(t, act, floor_set):
    n = len(act)
    if n < 2:
        return set()
    gaps = [t[act[p + 1]] - t[act[p]] for p in range(n - 1)]
    sp = median(gaps)
    if sp is None:
        sp = 0.0
    lim = max(RESTART_GAP, 5.0 * sp)
    rest = set()
    for p in range(1, n):
        # indices are time-ordered, so any index strictly between two
        # consecutive active readings is a floor reading between them
        has_floor = act[p] - act[p - 1] > 1
        if has_floor or (t[act[p]] - t[act[p - 1]]) >= lim:
            rest.add(act[p])
    return rest


def is_transient(i, t, x, act, rest_times, glitch):
    pos = bisect.bisect_right(rest_times, t[i]) - 1
    if pos < 0:
        return False
    rt = rest_times[pos]
    if t[i] - rt > RESTART_WIN:
        return False
    lo = rt + RESTART_WIN
    hi = lo + 7.0
    ref = [x[j] for j in act
           if j not in glitch and lo < t[j] <= hi]
    if len(ref) < 3:
        return False
    d = x[i] - median(ref)
    return d > RESTART_DEV or d < -RESTART_LOW


# ---------------------------------------------------------------- day levels

class DayLevels:
    __slots__ = ("tm", "y", "w", "first", "day", "b")

    def __init__(self, tm, y, w, first, day):
        self.tm = tm
        self.y = y
        self.w = w
        self.first = first
        self.day = day
        self.b = len(tm)


def day_levels(t, x, idx):
    bins = {}
    for i in idx:
        d = math.floor(t[i])
        b = bins.get(d)
        if b is None:
            bins[d] = ([x[i]], [t[i]])
        else:
            b[0].append(x[i])
            b[1].append(t[i])
    days = sorted(bins)
    tm, y, w, first = [], [], [], []
    for d in days:
        xs, ts = bins[d]
        y.append(median(xs))
        w.append(math.sqrt(min(len(xs), 4)))
        tm.append(median(ts))
        first.append(min(ts))
    return DayLevels(tm, y, w, first, days)


# ---------------------------------------------------------------- prefix sums

class Prefix:
    """Weighted prefix sums over day bins; u scaled to [0, 1]."""

    __slots__ = ("W", "T", "T2", "T3", "T4", "Y", "TY", "T2Y", "YY",
                 "u", "b", "S0", "Sy", "Syy")

    def __init__(self, dl):
        b = dl.b
        tm, y, w = dl.tm, dl.y, dl.w
        u0 = tm[0]
        span = max(tm[-1] - tm[0], 1.0)
        u = [(v - u0) / span for v in tm]
        W = [0.0] * (b + 1)
        T = [0.0] * (b + 1)
        T2 = [0.0] * (b + 1)
        T3 = [0.0] * (b + 1)
        T4 = [0.0] * (b + 1)
        Y = [0.0] * (b + 1)
        TY = [0.0] * (b + 1)
        T2Y = [0.0] * (b + 1)
        YY = [0.0] * (b + 1)
        for j in range(b):
            wj = w[j]
            uj = u[j]
            yj = y[j]
            u2 = uj * uj
            W[j + 1] = W[j] + wj
            T[j + 1] = T[j] + wj * uj
            T2[j + 1] = T2[j] + wj * u2
            T3[j + 1] = T3[j] + wj * u2 * uj
            T4[j + 1] = T4[j] + wj * u2 * u2
            Y[j + 1] = Y[j] + wj * yj
            TY[j + 1] = TY[j] + wj * uj * yj
            T2Y[j + 1] = T2Y[j] + wj * u2 * yj
            YY[j + 1] = YY[j] + wj * yj * yj
        self.W, self.T, self.T2, self.T3, self.T4 = W, T, T2, T3, T4
        self.Y, self.TY, self.T2Y, self.YY = Y, TY, T2Y, YY
        self.u = u
        self.b = b
        self.S0 = W[b]
        self.Sy = Y[b]
        self.Syy = YY[b]

    def fit2(self, s1, s2, sgy):
        s0 = self.S0
        sy = self.Sy
        det = s0 * s2 - s1 * s1
        if det <= 1e-12 * max(s0 * s2, 1e-300):
            return None
        c = (s0 * sgy - s1 * sy) / det
        if c <= 0:
            return None
        a = (sy - c * s1) / s0
        sse = self.Syy - a * sy - c * sgy
        if sse < 0.0:
            sse = 0.0
        return (sse, a, c)


def coarse_search(pf, dl):
    """Best upward step or pulse model. Returns (sse, kind, k, m, a, c)."""
    b = pf.b
    W, Y = pf.W, pf.Y
    S0, Sy, Syy = pf.S0, pf.Sy, pf.Syy
    best = None

    def consider(s1, s2, sgy, kind, k, m):
        nonlocal best
        det = S0 * s2 - s1 * s1
        if det <= 1e-12 * max(S0 * s2, 1e-300):
            return
        c = (S0 * sgy - s1 * Sy) / det
        if c <= 0:
            return
        a = (Sy - c * s1) / S0
        sse = Syy - a * Sy - c * sgy
        if sse < 0.0:
            sse = 0.0
        if best is None or sse < best[0]:
            best = (sse, kind, k, m, a, c)

    # steps: g = 1 from k on
    for k in range(3, b - 2):
        sw = W[b] - W[k]
        consider(sw, sw, Y[b] - Y[k], "step", k, b)
    # pulses: g = 1 on [k, m); incremental sums over m for fixed k
    for k in range(3, b - 4):
        sw = dl.w[k]
        sgy = dl.w[k] * dl.y[k]
        m_max = min(k + PULSE_MAX, b - 3)
        for m in range(k + 2, m_max + 1):
            sw += dl.w[m - 1]
            sgy += dl.w[m - 1] * dl.y[m - 1]
            consider(sw, sw, sgy, "pulse", k, m)
    return best


def model_g(kind, k, m, j):
    if kind == "step":
        return 1.0 if j >= k else 0.0
    return 1.0 if k <= j < m else 0.0


# ---------------------------------------------------------------- onset fits

def ramp_step_onset(pf, dl, fallback_k):
    b = pf.b
    W, T, T2, Y, TY = pf.W, pf.T, pf.T2, pf.Y, pf.TY
    u = pf.u
    best_sse = None
    best_k = fallback_k
    for k in range(3, b):
        tau = u[k]
        for jr, r in enumerate(RAMPS):
            if r == 0:
                sw = W[b] - W[k]
                f = pf.fit2(sw, sw, Y[b] - Y[k])
            else:
                rho = r / max(dl.tm[-1] - dl.tm[0], 1.0)
                # first bin with u >= tau + rho
                target = tau + rho
                i2 = k
                while i2 < b and u[i2] < target:
                    i2 += 1
                rw = W[i2] - W[k]
                rt = T[i2] - T[k]
                rt2 = T2[i2] - T2[k]
                ry = Y[i2] - Y[k]
                rty = TY[i2] - TY[k]
                s1 = (rt - tau * rw) / rho + (W[b] - W[i2])
                s2 = (rt2 - 2 * tau * rt + tau * tau * rw) / (rho * rho) \
                    + (W[b] - W[i2])
                sgy = (rty - tau * ry) / rho + (Y[b] - Y[i2])
                f = pf.fit2(s1, s2, sgy)
            if f is None:
                continue
            score = f[0] * (1.0 + 0.02 * jr)
            if best_sse is None or score < best_sse:
                best_sse = score
                best_k = k
    return best_k


def hinge_onset(pf, dl, fallback_k, min_k=3):
    b = pf.b
    W, T, T2, T3, T4, Y, TY, T2Y = (pf.W, pf.T, pf.T2, pf.T3, pf.T4,
                                   pf.Y, pf.TY, pf.T2Y)
    u = pf.u
    best_sse = None
    best_k = fallback_k
    for k in range(max(3, min_k), b - 2):
        tau = u[k]
        t2 = tau * tau
        # p = 1
        s1 = (T[b] - T[k]) - tau * (W[b] - W[k])
        s2 = (T2[b] - T2[k]) - 2 * tau * (T[b] - T[k]) + t2 * (W[b] - W[k])
        sgy = (TY[b] - TY[k]) - tau * (Y[b] - Y[k])
        f = pf.fit2(s1, s2, sgy)
        if f is not None and (best_sse is None or f[0] < best_sse):
            best_sse = f[0]
            best_k = k
        # p = 2
        s1 = (T2[b] - T2[k]) - 2 * tau * (T[b] - T[k]) + t2 * (W[b] - W[k])
        s2 = ((T4[b] - T4[k]) - 4 * tau * (T3[b] - T3[k])
              + 6 * t2 * (T2[b] - T2[k]) - 4 * tau * t2 * (T[b] - T[k])
              + t2 * t2 * (W[b] - W[k]))
        sgy = (T2Y[b] - T2Y[k]) - 2 * tau * (TY[b] - TY[k]) \
            + t2 * (Y[b] - Y[k])
        f = pf.fit2(s1, s2, sgy)
        if f is not None and (best_sse is None or f[0] < best_sse):
            best_sse = f[0]
            best_k = k
    return best_k


# ---------------------------------------------------------------- detect

def bin_to_time(k, dl, t, act):
    tf = dl.first[k]
    tp = None
    for i in act:
        if t[i] < tf:
            tp = t[i]
        else:
            break
    return (tp + tf) / 2.0 if tp is not None else tf


def minima_ok(t, act, tau):
    before = [t[i] for i in act if t[i] < tau]
    after = [t[i] for i in act if t[i] >= tau]
    return (len(before) >= 6 and before[-1] - before[0] >= 10
            and len(after) >= 7 and after[-1] - after[0] >= 14)


def detect(t, x, act, keep):
    dl = day_levels(t, x, keep)
    b = dl.b
    if b < 6:
        return "no_change", None
    y = dl.y
    tm = dl.tm
    pf = Prefix(dl)
    best = coarse_search(pf, dl)
    if best is None:
        return "no_change", None
    # one Huber reweighting pass, then redo the search
    _, kind, k0, m0, a0, c0 = best
    res = [y[j] - a0 - c0 * model_g(kind, k0, m0, j) for j in range(b)]
    sig_r = 1.4826 * median([abs(r) for r in res])
    if sig_r and sig_r > 0:
        w2 = [dl.w[j] * min(1.0, 2.0 * sig_r / abs(res[j]))
              if res[j] != 0 else dl.w[j] for j in range(b)]
        dl2 = DayLevels(tm, y, w2, dl.first, dl.day)
        pf2 = Prefix(dl2)
        best2 = coarse_search(pf2, dl2)
        if best2 is not None:
            best = best2
            pf = pf2
            dl = dl2
    _, kind, k0, m0, a0, c0 = best
    pre = y[:k0]
    b0 = median(pre)
    hi0 = quantile(pre, 0.9)
    # 3-bin rolling median
    sm = []
    for j in range(b):
        lo = max(0, j - 1)
        hi = min(b, j + 2)
        sm.append(median(y[lo:hi]))
    # local noise scale: residuals of pre levels from their rolling median.
    # The global MAD is inflated when the baseline alternates between
    # operating levels; the local scale reflects within-level noise.
    pre_res = [abs(y[j] - sm[j]) for j in range(k0)]
    sig_p = max(0.01, 1.4826 * median(pre_res)) if pre_res else 0.01
    post_sm = sm[k0:]
    p90 = quantile(post_sm, 0.9)
    tq = tm[k0] + 0.75 * (tm[b - 1] - tm[k0])
    tail_y = [y[j] for j in range(k0, b) if tm[j] >= tq]
    e_val = median(tail_y)
    if p90 - b0 < max(DELTA, Z * sig_p) or p90 - hi0 < DELTA / 2:
        return "no_change", None
    rho = (e_val - hi0) / (p90 - hi0)
    half = b0 + 0.5 * (p90 - b0)
    if rho <= SPIKE_REC:
        el = [i for i in keep if t[i] >= dl.first[k0] and x[i] >= half]
        if len(el) < SPIKE_N or t[el[-1]] - t[el[0]] < SPIKE_SPAN:
            return "no_change", None
        # last bin holding an el reading
        day_to_idx = {d: j for j, d in enumerate(dl.day)}
        last_bin = max(day_to_idx[math.floor(t[i])] for i in el)
        thresh = b0 + 0.8 * (p90 - b0)
        rec = sum(1 for j in range(b)
                  if (j < k0 or j > last_bin) and y[j] >= thresh)
        if rec > 1:
            return "no_change", None
        kp = k0 + max(range(len(post_sm)), key=lambda r: post_sm[r])
        dl_pre = DayLevels(tm[:kp + 1], y[:kp + 1], dl.w[:kp + 1],
                           dl.first[:kp + 1], dl.day[:kp + 1])
        pf_pre = Prefix(dl_pre)
        k = ramp_step_onset(pf_pre, dl_pre, k0)
        label = "spike_recovery"
    else:
        mid_t = tm[k0] + 0.5 * (tm[b - 1] - tm[k0])
        ph = [y[j] for j in range(k0, b) if tm[j] >= mid_t]
        for q in (0.25, 0.5, 0.75):
            if quantile(ph, q) - quantile(pre, q) < DELTA:
                return "no_change", None
        if median(ph) - b0 < Z * sig_p:
            return "no_change", None
        span = tm[b - 1] - tm[k0]
        mid = [y[j] for j in range(k0, b)
               if tm[k0] + span / 3 <= tm[j] < tm[k0] + 2 * span / 3]
        last = [y[j] for j in range(k0, b)
                if tm[j] >= tm[k0] + 2 * span / 3]
        rise = False
        if len(mid) >= 2 and len(last) >= 2:
            l2 = median(mid)
            l3 = median(last)
            sig_d = max(0.01, 1.4826 * median([abs(y[j] - sm[j])
                                              for j in range(b)]))
            se = 2.0 * sig_d * math.sqrt(1.0 / len(mid) + 1.0 / len(last))
            rise = (l3 - l2) >= max(RISE_MIN, RISE_FRAC * (l3 - b0),
                                   RISE_Z * se)
        if rise:
            # onset cannot precede the first clear departure of the
            # smoothed levels from the pre-change baseline; an earlier
            # hinge vertex is just a pre-onset operating level
            dep = None
            for j in range(b):
                if sm[j] >= b0 + DELTA:
                    dep = j
                    break
            k = hinge_onset(pf, dl, k0, dep if dep is not None else 3)
            label = "sustained_rise"
        else:
            k = ramp_step_onset(pf, dl, k0)
            label = "step_stable"
    onset = bin_to_time(k, dl, t, act)
    if not minima_ok(t, act, onset):
        return "no_change", None
    return label, onset


# ---------------------------------------------------------------- rule C tail

def c_tail(t, x, act, glitch, keep, rest, s):
    ng = [i for i in act if i not in glitch]
    if len(ng) < 8:
        return None
    cut_t = t[ng[-6]]
    base = [i for i in keep if t[i] < cut_t]
    if not base:
        return None
    recent = [x[i] for i in base if t[i] >= t[base[-1]] - 14.0]
    if len(recent) < 6:
        recent = [x[i] for i in base[-6:]]
    if not recent:
        return None
    b_ref = median(recent)
    dl_base = day_levels(t, x, base)
    hi_all = quantile(dl_base.y, 0.95)
    if hi_all is None:
        return None
    thr = max(b_ref + max(C_DELTA, C_Z * s), hi_all + DELTA / 2)
    tail = []
    p = len(act) - 1
    while p >= 0:
        idx = act[p]
        if idx in glitch:
            p -= 1
            continue
        if x[idx] < thr:
            break
        tail.append(idx)
        p -= 1
    tail.reverse()
    k = len(tail)
    if k < 2 or k > 5:
        return None
    pf = act.index(tail[0])
    if pf == 0:
        return None
    prev = t[act[pf - 1]]
    if tail[0] in rest:
        return None
    if t[act[-1]] - (prev + t[tail[0]]) / 2.0 >= 7.0:
        return None
    return pf


# ---------------------------------------------------------------- solve

def solve(t, v):
    x = [LN(vi) for vi in v]
    act = split_active(x)
    if len(act) < 15 or t[act[-1]] - t[act[0]] < 14:
        return "insufficient_data", None
    floor_set = set(range(len(t))) - set(act)
    s, glitch = flag_glitches(t, x, act)
    rest = find_restarts(t, act, floor_set)
    rest_times = sorted(t[i] for i in rest)
    keep = [i for i in act
            if i not in glitch
            and not is_transient(i, t, x, act, rest_times, glitch)]
    tail = c_tail(t, x, act, glitch, keep, rest, s)
    if tail is not None:
        cut = t[act[tail]]
        act2 = [i for i in act if t[i] < cut]
        keep2 = [i for i in keep if t[i] < cut]
        lab, on = detect(t, x, act2, keep2)
        if lab != "no_change":
            return lab, on
        return "insufficient_data", None
    return detect(t, x, act, keep)


# ---------------------------------------------------------------- main

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        return 0
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        label, onset = "no_change", None
        t = None
        try:
            with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
                d = json.loads(f.read())
            t = d["timestamps"]
            v = d["values"]
            label, onset = solve(t, v)
        except Exception:
            label, onset = "no_change", None
        if onset is not None and t:
            onset = round(min(max(onset, t[0]), t[-1]), 4)
        out = {"label": label, "onset_time": onset}
        try:
            with open(os.path.join(out_dir, stem + ".out"), "w",
                      encoding="utf-8") as f:
                f.write(json.dumps(out) + "\n")
        except OSError:
            pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
