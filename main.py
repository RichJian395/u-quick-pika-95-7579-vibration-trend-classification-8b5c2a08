#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file in MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...], "values": [...]} and writes one JSON line per case
to the matching .out file in MAKEFUN_OUTPUT_DIR (default /output):
{"label": <one of the five labels>, "onset_time": <number or null>}.

Method (standard library only, deterministic, no network):
  1. Estimate the operating level as the densest cluster of log-values
     (symmetric +/-0.12 dex window). Readings far below it (inactive
     floor readings) are excluded from the "active" set used for the
     data-sufficiency rules.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, means insufficient_data.
  3. Remove isolated HIGH sensor glitches (a single reading far above
     both neighbours) for shape analysis only; the sufficiency counts
     keep glitches, as the rules require. Low readings are never
     stripped: a low reading inside an elevated stretch is a genuine
     baseline reading, not a glitch.
  4. Build two robust baseline curves over equal-time bins: a low curve
     (10th percentile per bin, tracking the baseline through glitches
     and cycles) and a mid curve (median per bin, which sees genuine
     departures). Empty bins take the last known level (a gap carries
     no information about a change).
  5. Classify from the curves: a level that keeps climbing to the end
     is a sustained rise; a level that jumps and then stays flat is a
     step; a level that peaks mid-series and returns near baseline is
     a spike; otherwise no change.
  6. Onset is refined from the raw cleaned readings inside the
     departure bin, at a threshold set by the shape (just above
     baseline noise for a slow rise; high for a fast step or spike so
     glitches cannot fire it). A change is confirmed only with at
     least 6 readings strictly before onset spanning at least 10 days
     and at least 7 readings at/after onset spanning at least 14 days;
     otherwise it is insufficient_data.
"""

import json
import math
import os
import sys
from bisect import bisect_left, bisect_right
from pathlib import Path


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def quantile_sorted(s, q):
    """q-th quantile of an already sorted list (linear interpolation)."""
    n = len(s)
    if n == 0:
        return 0.0
    if n == 1:
        return s[0]
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return s[lo] * (1.0 - frac) + s[hi] * frac


def mad(xs):
    m = median(xs)
    return median([abs(x - m) for x in xs])


def operating_level(values):
    """Densest cluster of log-values: most neighbours within +/-0.12 dex."""
    logs = sorted(math.log10(v) for v in values if v > 0)
    if not logs:
        return 0.0
    best_i = 0
    best_n = 0
    for i, x in enumerate(logs):
        lo = bisect_left(logs, x - 0.12)
        hi = bisect_right(logs, x + 0.12)
        if hi - lo > best_n:
            best_n = hi - lo
            best_i = i
    x = logs[best_i]
    cluster = [10.0 ** v for v in logs if x - 0.12 <= v <= x + 0.12]
    return median(cluster)


def remove_glitches(times, values):
    """Drop isolated HIGH readings far above both neighbours (shape only)."""
    n = len(values)
    if n < 5:
        return list(range(n))
    keep = []
    for i in range(n):
        neigh = []
        for k in (i - 2, i - 1, i + 1, i + 2):
            if 0 <= k < n:
                neigh.append(values[k])
        if not neigh:
            keep.append(i)
            continue
        m = median(neigh)
        if m > 0 and values[i] > 2.2 * m:
            continue  # isolated high glitch: both sides sit near the level
        keep.append(i)
    if len(keep) < 3:  # never strip the series bare
        return list(range(n))
    return keep


def bin_curves(times, values):
    """Low (10th pct), mid (median) and high (75th pct) per-bin levels.

    Empty bins take the last known level (a gap carries no information
    about a change). Returns (low, mid, high, t0, bin_width). Bin width
    targets ~7.5 days.
    """
    t0, t1 = times[0], times[-1]
    span = t1 - t0
    if span <= 0:
        m = median(values)
        return [m], [m], [m], t0, 1.0
    nbins = int(round(span / 7.5))
    nbins = max(12, min(48, nbins))
    width = span / nbins
    buckets = [[] for _ in range(nbins)]
    for t, v in zip(times, values):
        b = int((t - t0) / width)
        if b >= nbins:
            b = nbins - 1
        buckets[b].append(v)

    def curve(q):
        levels = []
        for b in buckets:
            if b:
                levels.append(quantile_sorted(sorted(b), q))
            else:
                levels.append(None)
        known = [i for i, x in enumerate(levels) if x is not None]
        if not known:
            m = median(values)
            return [m] * nbins
        last = levels[known[0]]
        for i in range(nbins):
            if levels[i] is None:
                levels[i] = last
            else:
                last = levels[i]
        return levels

    return curve(0.10), curve(0.50), curve(0.75), t0, width


def _confirm(times_all, a_times, onset):
    """Confirmed-change check: >=6 readings strictly before onset
    spanning >=10 days, >=7 at/after onset spanning >=14 days."""
    pre = [t for t in a_times if t < onset]
    post = [t for t in a_times if t >= onset]
    pre_ok = len(pre) >= 6 and (pre[-1] - pre[0] >= 10.0 if len(pre) >= 2 else False)
    post_ok = len(post) >= 7 and (post[-1] - post[0] >= 14.0 if len(post) >= 2 else False)
    if not pre_ok:
        # The floor cut may have eaten a genuine pre-change baseline:
        # retry with every reading before onset.
        pre_all = [t for t in times_all if t < onset]
        if len(pre_all) >= 6 and len(pre_all) >= 2 and pre_all[-1] - pre_all[0] >= 10.0:
            pre_ok = True
    return pre_ok and post_ok


def _spike_from_high(c_times, c_vals, high, base_mid, base_high,
                     peak_high, t0, width, times_all, a_times):
    """Onset for a short spike found only by the high-quantile curve.

    Requires a run of at least 4 consecutive cleaned readings above
    the threshold, so a glitch cluster (at most a couple of adjacent
    readings) cannot fire it.
    """
    nb = len(high)
    thr_level = base_high + 0.50 * (peak_high - base_high)
    dep_bin = None
    for i, lv in enumerate(high):
        if lv > thr_level:
            dep_bin = i
            break
    if dep_bin is None:
        return "no_change", None
    scan_start = max(t0, t0 + dep_bin * width - width)
    scan_end = t0 + (dep_bin + 1) * width
    thr = base_mid + 0.50 * (peak_high - base_mid)
    sus_thr = base_mid + 0.30 * (peak_high - base_mid)
    onset = None
    onset_idx = None
    for i in range(len(c_times)):
        t = c_times[i]
        if t < scan_start or t > scan_end:
            continue
        if c_vals[i] > thr:
            nxt = c_vals[i + 1:i + 4]
            if len(nxt) >= 3 and all(x > sus_thr for x in nxt):
                onset = t
                onset_idx = i
                break
    if onset is None:
        return "no_change", None
    if onset_idx > 0 and c_times[onset_idx] - c_times[onset_idx - 1] <= 4.0:
        onset = 0.5 * (c_times[onset_idx - 1] + c_times[onset_idx])
    onset = min(max(onset, times_all[0]), times_all[-1])
    if not _confirm(times_all, a_times, onset):
        return "insufficient_data", None
    return "spike_recovery", onset


def classify(times, values):
    n = len(times)
    if n == 0:
        return "insufficient_data", None
    op = operating_level(values)
    if op <= 0:
        return "insufficient_data", None
    floor_thr = 0.12 * op
    active = [(t, v) for t, v in zip(times, values) if v >= floor_thr]
    if len(active) < 15:
        return "insufficient_data", None
    a_times = [t for t, _ in active]
    if a_times[-1] - a_times[0] < 14.0:
        return "insufficient_data", None

    # Shape analysis on glitch-cleaned active readings.
    a_vals = [v for _, v in active]
    keep = remove_glitches(a_times, a_vals)
    c_times = [a_times[i] for i in keep]
    c_vals = [a_vals[i] for i in keep]
    if len(c_times) < 8:
        c_times, c_vals = a_times, a_vals

    low, mid, high, t0, width = bin_curves(c_times, c_vals)
    nb = len(low)
    base_low = median(low[:2])
    base_mid = median(mid[:2])
    end_low = median(low[-2:])
    peak_mid = max(mid)
    pidx = mid.index(peak_mid)
    if base_low <= 0 or base_mid <= 0:
        return "no_change", None
    rise_mag = (peak_mid - base_low) / base_low
    end_mag = (end_low - base_low) / base_low

    def high_spike():
        # The median curve can miss a short spike: only a few readings
        # in a 7.5-day bin are elevated, so the bin median never moves.
        # A high-quantile curve sees it. A genuine spike is a run of
        # consecutive elevated readings confined to one or two bins;
        # glitches raise the high curve in many bins at once.
        base_high = median(high[:2])
        end_high = median(high[-2:])
        peak_high = max(high)
        pidx_high = high.index(peak_high)
        if base_high <= 0:
            return None
        high_mag = (peak_high - base_high) / base_high
        end_high_mag = (end_high - base_high) / base_high
        near_peak = sum(1 for lv in high
                        if lv > base_high + 0.70 * (peak_high - base_high))
        if (high_mag >= 0.50 and pidx_high < nb - 2
                and end_high_mag < 0.25 and near_peak <= 4):
            label2, onset2 = _spike_from_high(
                c_times, c_vals, high, base_mid, base_high, peak_high,
                t0, width, times, a_times)
            if label2 == "spike_recovery":
                return label2, onset2
        return None

    if rise_mag < 0.20 and end_mag < 0.15:
        found = high_spike()
        if found is not None:
            return found
        return "no_change", None

    # Departure bin for the label: first mid bin clearly above baseline,
    # and it must persist into one of the next two bins (a lone reading
    # in a sparse bin cannot fire a departure on its own).
    dep_thr = base_mid + 0.30 * (peak_mid - base_mid)
    change_bin = None
    for i, lv in enumerate(mid):
        if lv > dep_thr:
            if i >= nb - 1 or any(x > dep_thr for x in mid[i + 1:i + 3]):
                change_bin = i
                break
    if change_bin is None:
        return "no_change", None

    if pidx < nb - 2 and rise_mag >= 0.35 and end_mag < 0.5 * rise_mag:
        label = "spike_recovery"
    elif end_mag >= 0.15:
        # Rise or step? A rise keeps climbing after the departure, a
        # step goes flat. Compare the first and last thirds of the
        # post-departure readings (robust to glitches and cycles);
        # fall back to the end-vs-departure bin levels when there are
        # too few post-departure readings for thirds.
        post = [v for t, v in zip(c_times, c_vals)
                if t >= t0 + change_bin * width]
        post_start = median(mid[change_bin:change_bin + 2])
        is_rise = False
        if len(post) >= 6:
            third = max(1, len(post) // 3)
            first_med = median(post[:third])
            last_med = median(post[-third:])
            if first_med > 0 and last_med > 1.3 * first_med:
                is_rise = True
        elif post_start > 0 and end_low > 1.15 * post_start:
            is_rise = True
        label = "sustained_rise" if is_rise else "step_stable"
    elif rise_mag >= 0.35 and end_mag < 0.15:
        label = "spike_recovery"
    else:
        found = high_spike()
        if found is not None:
            return found
        return "no_change", None

    # ---- onset refinement inside the departure bin ----
    span = times[-1] - times[0]
    if label == "sustained_rise":
        # Slow departure: threshold just above baseline noise, so the
        # cycle cannot fire it. Noise from the first 10 days, which a
        # confirmed change always leaves pre-onset.
        early = [v for t, v in zip(c_times, c_vals) if t <= t0 + 10.0]
        if len(early) < 4:
            early = c_vals[:max(4, len(c_vals) // 10)]
        noise = mad(early)
        thr = base_mid + max(0.15 * base_mid, 3.0 * noise)
        sus_thr = base_mid * 1.05
        dep_bin = None
        for i, lv in enumerate(mid):
            if lv > thr:
                if i >= nb - 1 or any(x > thr for x in mid[i + 1:i + 3]):
                    dep_bin = i
                    break
        if dep_bin is None:
            dep_bin = change_bin
    else:
        # Fast step or spike: the departure bin is the first bin whose
        # level clears base + 0.6 of the range. A lower fraction lets
        # glitch-driven bins fire (a glitch-heavy series can hold its
        # bin medians at half the peak for several bins). The reading
        # threshold is then the max of that level and the 90th
        # percentile of the readings before that bin, so glitches
        # cannot fire the onset either.
        dep_bin0 = None
        for i, lv in enumerate(mid):
            if lv > base_mid + 0.60 * (peak_mid - base_mid):
                if i >= nb - 1 or any(
                        x > base_mid + 0.60 * (peak_mid - base_mid)
                        for x in mid[i + 1:i + 3]):
                    dep_bin0 = i
                    break
        if dep_bin0 is None:
            dep_bin0 = change_bin
        pre = [v for t, v in zip(c_times, c_vals)
               if t < t0 + dep_bin0 * width]
        p90 = quantile_sorted(sorted(pre), 0.90) if pre else base_mid
        thr = max(base_mid + 0.60 * (peak_mid - base_mid),
                  p90 + 0.10 * (peak_mid - base_mid))
        sus_thr = base_mid + 0.30 * (peak_mid - base_mid)
        dep_bin = None
        for i, lv in enumerate(mid):
            if lv > thr:
                if i >= nb - 1 or any(x > thr for x in mid[i + 1:i + 3]):
                    dep_bin = i
                    break
        if dep_bin is None:
            dep_bin = dep_bin0

    # A change can straddle a bin edge (a finite ramp starts in the
    # previous bin, whose median still looks pre-change), so for a fast
    # step or spike scan from one bin before the departure bin. A slow
    # rise keeps the departure bin itself: scanning earlier lets a
    # cycle high phase fire the noise-based threshold.
    bin_start = t0 + dep_bin * width
    bin_end = bin_start + width
    if label == "sustained_rise":
        scan_start = bin_start
    else:
        scan_start = max(t0, bin_start - width)
    onset = None
    onset_idx = None
    for i in range(len(c_times)):
        t = c_times[i]
        if t < scan_start or t > bin_end:
            continue
        if c_vals[i] > thr:
            nxt = c_vals[i + 1:i + 4]
            if nxt and median(nxt) > sus_thr:
                onset = t
                onset_idx = i
                break
            if not nxt:
                onset = t
                onset_idx = i
                break
    if onset is None:
        # Fall back to the first reading inside the scanned window.
        for i in range(len(c_times)):
            if scan_start <= c_times[i] <= bin_end:
                onset = c_times[i]
                onset_idx = i
                break
    if onset is None:
        onset = bin_start
        onset_idx = 0
        for i, t in enumerate(c_times):
            if t >= onset:
                onset_idx = i
                break
    # Midpoint with the previous reading only when it is close; across
    # a long gap the first elevated reading itself is the safe estimate.
    if onset_idx is not None and onset_idx > 0:
        if c_times[onset_idx] - c_times[onset_idx - 1] <= 4.0:
            onset = 0.5 * (c_times[onset_idx - 1] + c_times[onset_idx])
    onset = min(max(onset, times[0]), times[-1])

    if not _confirm(times, a_times, onset):
        return "insufficient_data", None
    return label, onset


def process(data):
    times = data["timestamps"]
    values = data["values"]
    if len(times) != len(values) or len(times) == 0:
        return {"label": "insufficient_data", "onset_time": None}
    pairs = sorted(zip(times, values))
    t = [p[0] for p in pairs]
    v = [p[1] for p in pairs]
    label, onset = classify(t, v)
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None:
            onset = t[len(t) // 2]
        onset = round(float(onset), 4)
    else:
        onset = None
    return {"label": label, "onset_time": onset}


def main():
    in_dir = Path(os.environ.get("MAKEFUN_INPUT_DIR", "/input"))
    out_dir = Path(os.environ.get("MAKEFUN_OUTPUT_DIR", "/output"))
    out_dir.mkdir(parents=True, exist_ok=True)
    in_files = sorted(in_dir.glob("*.in"))
    if not in_files:
        return 0
    for in_file in in_files:
        data = json.loads(in_file.read_text(encoding="utf-8"))
        result = process(data)
        out_file = out_dir / (in_file.stem + ".out")
        out_file.write_text(json.dumps(result) + "\n", encoding="utf-8")
        try:
            os.chmod(out_file, 0o644)
        except OSError:
            pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
