"""Vibration trend classification and onset estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...], "values": [...]} and writes one JSON line per case to
MAKEFUN_OUTPUT_DIR (default /output): {"label": ..., "onset_time": ...}.

Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data.  Standard library only; deterministic; no I/O besides
the input/output directories.
"""

import json
import os

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return float(s[m])
    return (s[m - 1] + s[m]) / 2.0


def rolling_median(ys, w=5):
    """Median filter with a centred window of w readings (odd)."""
    n = len(ys)
    half = w // 2
    out = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out.append(median(ys[lo:hi]))
    return out


def mad_sigma(residuals):
    """Robust noise scale from residuals (median absolute deviation)."""
    if not residuals:
        return 0.0
    med = median(residuals)
    return 1.4826 * median([abs(r - med) for r in residuals])


def detect_floor(vs):
    """Low inactive (floor) readings.

    Floor values sit far below the active level: they form a tight cluster
    near the bottom while the active baseline is several times higher.
    Estimate the active level as the median of the non-floor values,
    iterating twice so a floor-dominated series still converges.
    """
    n = len(vs)
    if n == 0:
        return [True] * n
    level = median(vs)
    floor = [False] * n
    for _ in range(3):
        if level <= 0.0:
            return [False] * n
        thr = 0.1 * level
        floor = [v < thr for v in vs]
        rest = [v for v, f in zip(vs, floor) if not f]
        if not rest:
            return floor
        new_level = median(rest)
        if abs(new_level - level) < 1e-12:
            level = new_level
            break
        level = new_level
    return floor


def detect_glitches(ts, ys, sigma, sm):
    """Isolated extreme single readings.

    Very conservative on purpose: the rest of the pipeline is median
    based, so only a reading that is both far from the local median
    (at least twice the local level) AND rare in value space (fewer
    than three readings near that value anywhere in the series) is
    dropped. Recurring operating levels must never be flagged, however
    far they sit from the majority level.

    `sm` is the precomputed rolling median of `ys` (passed in so the
    caller does not pay for a second median-filter pass).
    """
    n = len(ys)
    bad = [False] * n
    if n < 3:
        return bad
    # Sorted copy once, so the rarity count per candidate is O(log n)
    # instead of a full scan (a bimodal series can otherwise produce
    # thousands of candidates).
    from bisect import bisect_left, bisect_right
    ordered = sorted(ys)
    for i in range(n):
        if abs(ys[i] - sm[i]) <= max(8.0 * sigma, 1.0 * abs(sm[i])):
            continue
        v = ys[i]
        tol = max(0.1 * abs(v), 3.0 * sigma)
        near = bisect_right(ordered, v + tol) - bisect_left(ordered, v - tol)
        if near < 3:
            bad[i] = True
    return bad


def confirmed(onset, ta):
    """A change is confirmed only with enough active readings around it:
    >= 6 strictly before onset spanning >= 10 days, and >= 7 at/after
    onset spanning >= 14 days."""
    pre = [t for t in ta if t < onset]
    post = [t for t in ta if t >= onset]
    if len(pre) < 6 or len(post) < 7:
        return False
    if pre[-1] - pre[0] < 10.0:
        return False
    if post[-1] - post[0] < 14.0:
        return False
    return True


def classify(ts, vs):
    n = len(ts)
    if n < 4:
        return "insufficient_data", None

    floor = detect_floor(vs)
    ta = [t for t, f in zip(ts, floor) if not f]
    ya = [v for v, f in zip(vs, floor) if not f]
    m = len(ta)

    # Rule A: fewer than 15 active readings.
    if m < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days.
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    # Noise scale from the active series against a rolling median.
    sm_all = rolling_median(ya)
    sigma = mad_sigma([y - s for y, s in zip(ya, sm_all)])
    level = median(ya)
    if sigma <= 0.0:
        sigma = 0.005 * max(level, 1e-9)
    sigma = max(sigma, 0.002 * max(level, 1e-9))

    glitch = detect_glitches(ta, ya, sigma, sm_all)
    tf = [t for t, g in zip(ta, glitch) if not g]
    yf = [y for y, g in zip(ya, glitch) if not g]
    if len(tf) < 8:  # nearly everything looked like a glitch: trust raw actives
        tf, yf = ta, ya
    sm = rolling_median(yf)

    k0 = max(3, len(yf) // 4)
    base0 = median(yf[:k0])
    base1 = median(yf[-k0:])
    span = tf[-1] - tf[0]

    # ---- spike_recovery: temporary elevation, then a return to baseline ----
    spike = _detect_spike(tf, yf, sm, base0, base1, sigma)
    if spike is not None:
        onset = spike
        if confirmed(onset, ta):
            return "spike_recovery", onset
        return "insufficient_data", None

    # ---- step_stable: abrupt (or finite-ramp) move to a higher plateau ----
    step = _detect_step(tf, yf, sm, sigma, span)
    if step is not None:
        onset = step
        if confirmed(onset, ta):
            return "step_stable", onset
        return "insufficient_data", None

    # ---- sustained_rise: baseline keeps rising through the end ----
    rise = _detect_rise(tf, yf, sm, base0, base1, sigma, span)
    if rise is not None:
        onset = rise
        if confirmed(onset, ta):
            return "sustained_rise", onset
        return "insufficient_data", None

    # ---- rule C: a clear upward departure only at the very end, with
    # only 2-5 elevated readings and a tail shorter than 7 days ----
    tail = _tail_departure(tf, yf, base0, sigma, ta)
    if tail:
        return "insufficient_data", None

    return "no_change", None


def _segment(sm, pk, thr, gap=3):
    """Contiguous run around the peak index where sm stays above thr.

    Short dips (up to `gap` readings) below the threshold do not break
    the run: a plateau that wobbles is one elevation, not two. The
    returned bounds are trimmed back to above-threshold readings.
    """
    lo = pk
    run = 0
    while lo > 0:
        if sm[lo - 1] > thr:
            lo -= 1
            run = 0
        else:
            run += 1
            if run > gap:
                break
            lo -= 1
    while lo < pk and sm[lo] <= thr:
        lo += 1
    hi = pk
    run = 0
    while hi < len(sm) - 1:
        if sm[hi + 1] > thr:
            hi += 1
            run = 0
        else:
            run += 1
            if run > gap:
                break
            hi += 1
    while hi > pk and sm[hi] <= thr:
        hi -= 1
    return lo, hi


def _detect_spike(tf, yf, sm, base0, base1, sigma):
    """Return the onset of a genuine spike, or None.

    A spike is a temporary elevation that recovers most of the way
    back toward the earlier baseline. The recovery test is relative
    to the spike height and uses the LOCAL pre-spike level (the median
    of the readings just before the elevation), because a bimodal
    series' first-quarter median can sit on one operating level and
    misjudge the return.
    """
    if base0 <= 0.0:
        return None
    peak = max(sm)
    if peak - base0 <= max(0.35 * base0, 5.0 * sigma):
        return None
    pk = sm.index(peak)
    # First pass with the global baseline, then refine against the
    # local pre-spike level.
    lo, hi = _segment(sm, pk, base0 + 0.6 * (peak - base0))
    pre = median(yf[max(0, lo - 15):lo]) if lo >= 3 else base0
    lo, hi = _segment(sm, pk, pre + 0.6 * (peak - pre))
    pre = median(yf[max(0, lo - 15):lo]) if lo >= 3 else base0
    count = hi - lo + 1
    if count < 4:
        return None
    if tf[hi] - tf[lo] < 2.0:
        return None
    # Recovery: the level after the elevation must come back most of
    # the way toward the earlier baseline.
    post = yf[hi + 1:]
    if len(post) < 3:
        return None
    rec_level = pre + 0.5 * (peak - pre)
    if median(post) > rec_level:
        return None
    if sum(1 for y in post if y <= rec_level) < 3:
        return None
    if lo == 0:
        return tf[0]
    return (tf[lo - 1] + tf[lo]) / 2.0


def _detect_step(tf, yf, sm, sigma, span):
    """Return the onset of an abrupt/ramp step to a higher plateau, or None."""
    m = len(yf)
    if m < 10:
        return None
    # Best split by a two-sample t-statistic on prefix means.
    pref = [0.0]
    for y in yf:
        pref.append(pref[-1] + y)
    best_k, best_t = -1, 0.0
    for k in range(5, m - 4):
        pre_mean = pref[k] / k
        post_mean = (pref[m] - pref[k]) / (m - k)
        jump = post_mean - pre_mean
        if jump <= 0.0:
            continue
        denom = sigma * ((1.0 / k + 1.0 / (m - k)) ** 0.5)
        if denom <= 0.0:
            continue
        tstat = jump / denom
        if tstat > best_t:
            best_t, best_k = tstat, k
    if best_k < 0 or best_t <= 6.0:
        return None
    pre_med = median(yf[:best_k])
    post_med = median(yf[best_k:])
    jump = post_med - pre_med
    if jump <= max(3.0 * sigma, 0.10 * pre_med):
        return None
    # Abruptness: most of the jump happens within a short window.
    t_split = tf[best_k]
    pre_w = [y for t, y in zip(tf, yf) if t_split - 5.0 <= t < t_split]
    post_w = [y for t, y in zip(tf, yf) if t_split <= t < t_split + 5.0]
    if len(pre_w) >= 2 and len(post_w) >= 2:
        wjump = abs(median(post_w) - median(pre_w))
        if wjump < 0.6 * jump:
            # Not abrupt: could still be a finite ramp to a plateau.
            if not _is_ramp_step(tf, sm, pre_med, post_med, jump, sigma, span):
                return None
    else:
        if not _is_ramp_step(tf, sm, pre_med, post_med, jump, sigma, span):
            return None
    # Still rising at the end? Then it is a rise, not a step: a
    # decelerating rise (or a rise interrupted by a gap) can complete
    # most of its climb inside the ramp window, but its last quarter
    # keeps climbing, while a real plateau is flat. Measure the slope
    # only AFTER the transition has essentially completed (smoothed
    # series within 5% of the new level, searched forward from the
    # split so an early restart transient cannot fool it), so a late
    # step is not mistaken for a rise.
    t_complete = None
    for t, s in zip(tf[best_k:], sm[best_k:]):
        if s > post_med - 0.05 * jump:
            t_complete = t
            break
    if t_complete is not None:
        t_tail = max(t_complete, tf[-1] - 0.25 * span)
        tail_t = [t for t in tf if t >= t_tail]
        tail_y = [y for t, y in zip(tf, yf) if t >= t_tail]
        if len(tail_t) >= 4 and tf[-1] - t_tail >= 7.0:
            slope, _ic = _line_fit(tail_t, tail_y)
            if slope * (tf[-1] - t_tail) > max(0.10 * jump, 4.0 * sigma):
                return None
    # The plateau must persist to the end.
    last_med = median(yf[-max(3, len(yf) // 10):])
    if abs(last_med - post_med) > max(0.3 * jump, 4.0 * sigma):
        return None
    # Onset: last reading still at the old level before the transition.
    # The midpoint of the jump is the stable reference: noise around the
    # old level (a fraction of sigma) must not pull the onset backwards.
    thr = pre_med + 0.5 * jump
    j = best_k
    while j > 0 and sm[j - 1] > thr:
        j -= 1
    if j == 0:
        return tf[0]
    return (tf[j - 1] + tf[j]) / 2.0


def _is_ramp_step(tf, sm, pre_med, post_med, jump, sigma, span):
    """A finite ramp to a plateau: the transition completes and the series
    then stays flat at the new level through the end."""
    lo_thr = pre_med + 0.1 * jump
    hi_thr = post_med - 0.1 * jump
    t10 = None
    t90 = None
    for t, s in zip(tf, sm):
        if t10 is None and s > lo_thr:
            t10 = t
        if t10 is not None and t90 is None and s > hi_thr:
            t90 = t
            break
    if t10 is None or t90 is None:
        return False
    if t90 - t10 > max(25.0, 0.35 * span):
        return False
    # Flat after the ramp: last quarter of the series near the plateau.
    tail = sm[len(sm) * 3 // 4:]
    if abs(median(tail) - post_med) > max(0.25 * jump, 4.0 * sigma):
        return False
    return True


def _line_fit(xs, ys):
    """Least-squares line; returns (slope, intercept)."""
    n = len(xs)
    sx = sum(xs)
    sy = sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    den = n * sxx - sx * sx
    if abs(den) < 1e-12:
        return 0.0, sy / n
    slope = (n * sxy - sx * sy) / den
    return slope, (sy - slope * sx) / n


def _kink_index(tf, sm, j1):
    """Index of the best two-line least-squares kink over [0, j1].

    Prefix sums make every candidate's SSE O(1), so the whole search
    is O(n) even for 30k readings.
    """
    n = j1 + 1
    sx = [0.0]
    sy = [0.0]
    sxx = [0.0]
    sxy = [0.0]
    syy = [0.0]
    for t, y in zip(tf[:n], sm[:n]):
        sx.append(sx[-1] + t)
        sy.append(sy[-1] + y)
        sxx.append(sxx[-1] + t * t)
        sxy.append(sxy[-1] + t * y)
        syy.append(syy[-1] + y * y)

    def sse(a, b):
        m = b - a
        if m < 2:
            return 1e18
        tx = sx[b] - sx[a]
        ty = sy[b] - sy[a]
        txx = sxx[b] - sxx[a]
        txy = sxy[b] - sxy[a]
        tyy = syy[b] - syy[a]
        den = m * txx - tx * tx
        if abs(den) < 1e-12:
            return tyy - ty * ty / m
        slope = (m * txy - tx * ty) / den
        ic = (ty - slope * tx) / m
        return max(0.0, tyy - ic * ty - slope * txy)

    best_tot, best_k = None, -1
    for k in range(4, n - 3):
        tot = sse(0, k) + sse(k, n)
        if best_tot is None or tot < best_tot:
            best_tot, best_k = tot, k
    return best_k


def _detect_rise(tf, yf, sm, base0, base1, sigma, span):
    """Return the onset of a sustained rise, or None."""
    if base0 <= 0.0:
        return None
    rise = base1 - base0
    if rise <= max(0.40 * base0, 6.0 * sigma):
        return None
    # Still rising near the end: the last stretch sits clearly above the
    # stretch a quarter earlier (a plateau would not).
    q = len(yf) // 4
    mid_med = median(yf[q * 2:q * 3]) if q >= 3 else base0
    if base1 - mid_med <= max(0.15 * rise, 3.0 * sigma):
        return None
    # Onset: the slope changes at the kink. Fit a line to the short
    # stretch just after the kink and back-extrapolate it to the
    # baseline band; that crossing is where the rise departs the old
    # level. A short window keeps a later plateau from flattening
    # the fitted slope.
    t_mid = base0 + 0.5 * rise
    j1 = None
    for j, s in enumerate(sm):
        if s >= t_mid:
            j1 = j
            break
    if j1 is None:
        return None
    k = _kink_index(tf, sm, j1)
    if k < 0:
        return tf[0]
    end = min(j1 + 1, k + 10)
    slope, ic = _line_fit(tf[k:end], sm[k:end])
    if slope <= 0.0:
        return tf[k]
    thr = base0 + max(2.0 * sigma, 0.05 * base0)
    t_cross = (thr - ic) / slope
    return min(max(t_cross, tf[0]), tf[k])


def _tail_departure(tf, yf, base0, sigma, ta):
    """Rule C: a clear upward departure only at the very end, 2-5 elevated
    readings, tail shorter than 7 days."""
    if base0 <= 0.0 or len(yf) < 2:
        return False
    thr = base0 + max(4.0 * sigma, 0.30 * base0)
    # Count the trailing run of elevated readings.
    k = 0
    while k < len(yf) and yf[-1 - k] > thr:
        k += 1
    if k < 2 or k > 5:
        return False
    first_tail = len(yf) - k
    if first_tail == 0:
        return False
    if yf[first_tail - 1] > thr:
        return False
    mid = (tf[first_tail - 1] + tf[first_tail]) / 2.0
    if ta[-1] - mid < 7.0:
        return True
    return False


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(n for n in os.listdir(in_dir) if n.endswith(".in"))
    for name in names:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        ts = [float(x) for x in data["timestamps"]]
        vs = [float(x) for x in data["values"]]
        label, onset = classify(ts, vs)
        out = {
            "label": label,
            "onset_time": (round(onset, 4) if onset is not None else None),
        }
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
