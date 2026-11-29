"""Vibration trend classification and onset estimation (make.fun).

Reads one JSON line {timestamps, values} from MAKEFUN_INPUT_DIR, writes
{label, onset_time} to MAKEFUN_OUTPUT_DIR. Stdlib only.
"""
import json
import math
import os
from bisect import bisect_left, bisect_right


def med(a):
    a = sorted(a)
    n = len(a)
    if n == 0:
        return None
    return a[n // 2] if n % 2 else 0.5 * (a[n // 2 - 1] + a[n // 2])


def classify(ts, vs):
    n = len(ts)
    lv = [math.log10(v) if v > 0 else -9.0 for v in vs]

    # ---- split low inactive-floor readings from active readings ----
    # Largest log gap (>=0.15 dex, >=8 readings each side) separates floor
    # from active; glitches (few readings) cannot form a side.
    order = sorted(range(n), key=lambda i: lv[i])
    sl = [lv[i] for i in order]
    thr = None
    best = None
    for k in range(n - 1):
        g = sl[k + 1] - sl[k]
        if g >= 0.15 and k + 1 >= 8 and n - k - 1 >= 8:
            if best is None or g > best[0]:
                best = (g, k)
    if best is not None:
        g, k = best
        thr = 0.5 * (sl[k] + sl[k + 1])
        below = [order[j] for j in range(k + 1)]
        above = [order[j] for j in range(k + 1, n)]
        tb = [ts[i] for i in below]
        ta = [ts[i] for i in above]
        rb = med([vs[i] for i in below])
        ra = med([vs[i] for i in above])
        ratio = ra / rb if rb and rb > 0 else 99.0
        # Clean time split (all below before all above or vice versa) with a
        # modest ratio and comparable spreads is a sharp step, not a floor.
        if max(tb) < min(ta) or max(ta) < min(tb):
            lb = sorted(lv[i] for i in below)
            la = sorted(lv[i] for i in above)
            sb = lb[int(0.75 * len(lb))] - lb[int(0.25 * len(lb))]
            sa = la[int(0.75 * len(la))] - la[int(0.25 * len(la))]
            if ratio <= 8 and sb <= 2.5 * max(sa, 0.01):
                thr = None
        # A short-lived upper cluster (a spike) is not the active set: the
        # floor split must leave an active set spanning most of the series,
        # unless the lower cluster is far below it (a real floor, e.g. dev-3).
        if thr is not None and ratio < 5:
            tot_span = ts[-1] - ts[0]
            if tot_span > 0 and max(ta) - min(ta) < 0.4 * tot_span:
                thr = None
    act = [True] * n if thr is None else [x >= thr for x in lv]

    ai = [i for i in range(n) if act[i]]
    bad = set()  # glitch values: timestamp counts, value excluded
    for i in range(n):
        if not act[i] and 0 < i < n - 1 and act[i - 1] and act[i + 1]:
            ai.append(i)
            bad.add(i)
    ai.sort()
    if len(ai) < 15:
        return "insufficient_data", None
    if ts[ai[-1]] - ts[ai[0]] < 14:
        return "insufficient_data", None
    for j, i in enumerate(ai):
        nb = [lv[ai[k]] for k in range(max(0, j - 3), min(len(ai), j + 4)) if k != j]
        if len(nb) >= 3 and abs(lv[i] - med(nb)) > 0.5 and max(nb) - min(nb) < 0.3:
            bad.add(i)
    pts = [(ts[i], lv[i]) for i in ai if i not in bad]
    pt_t = [t for (t, _) in pts]
    floor_t = [ts[i] for i in range(n) if not act[i]]
    if len(pts) < 10:
        return "no_change", None

    t0, t1 = ts[ai[0]], ts[ai[-1]]
    span = t1 - t0
    w = max(1.0, min(14.0, span / 50.0))
    nb = int(span / w) + 1
    bins = [[] for _ in range(nb)]
    for (t, v) in pts:
        bins[min(int((t - t0) / w), nb - 1)].append(v)
    bmed = [med(b) if b else None for b in bins]
    sm = []
    for k in range(nb):
        vals = [bmed[j] for j in range(max(0, k - 2), min(nb, k + 3))
                if bmed[j] is not None]
        sm.append(med(vals) if vals else None)
    fill = list(sm)
    last = None
    for k in range(nb):
        if fill[k] is None:
            fill[k] = last
        else:
            last = fill[k]
    last = None
    for k in range(nb - 1, -1, -1):
        if fill[k] is None:
            fill[k] = last
        else:
            last = fill[k]
    if all(x is None for x in fill):
        return "no_change", None
    res = [v - fill[min(nb - 1, int((t - t0) / w))] for (t, v) in pts]
    sigma = 1.4826 * med([abs(r) for r in res])
    kmed = med([len(b) for b in bins if b]) or 1
    sbin = sigma / math.sqrt(max(1.0, kmed))
    d = max(0.06, 3.5 * sbin)

    def lvl(a, b):
        vv = [sm[k] for k in range(nb)
              if sm[k] is not None and a <= t0 + (k + 0.5) * w <= b]
        return med(vv) if vv else None

    def base_level(frac):
        vv = [v for (t, v) in pts if t <= t0 + frac * span]
        return med(vv) if len(vv) >= 5 else None

    b0 = base_level(0.25)
    if b0 is None:
        b0 = base_level(0.4)
    if b0 is None:
        b0 = med([v for (_, v) in pts])

    # ---- sustained departure segments on the smoothed level ----
    above = [k for k in range(nb) if sm[k] is not None and sm[k] > b0 + d]
    segs = []
    for k in above:
        if segs and k - segs[-1][1] <= 2:
            segs[-1][1] = k
        else:
            segs.append([k, k])

    def seg_ok(s):
        if s[1] - s[0] + 1 >= 2:
            return True
        pp = [t for (t, v) in pts
              if t0 + s[0] * w - w <= t <= t0 + (s[1] + 1) * w + w and v > b0 + d]
        return len(pp) >= 4 and len(pp) > 1 and max(pp) - min(pp) >= 2

    segs = [s for s in segs if seg_ok(s)]
    # NOTE: no early return here -- a short spike forms no binned segment
    # and is caught by the raw-reading cluster check below; a tail
    # departure is caught by the tail scan. infos is empty when segs is.

    last_nn = max(k for k in range(nb) if sm[k] is not None)

    def earlier_level(t_on, level, tol=0.05):
        run = []
        for k in range(nb):
            bt = t0 + (k + 0.5) * w
            if bt >= t_on:
                break
            if sm[k] is not None and abs(sm[k] - level) <= tol:
                run.append(bt)
            elif sm[k] is not None:
                run = []
        return len(run) >= 4 and run[-1] - run[0] >= 7

    def seg_info(s):
        st = t0 + s[0] * w
        en = t0 + (s[1] + 1) * w
        peak = max(sm[k] for k in range(s[0], s[1] + 1) if sm[k] is not None)
        # recovery: the level after the segment (next few non-empty bins,
        # however far away a sampling gap puts them) drops well below the
        # peak and back near the baseline
        post = [sm[k] for k in range(s[1] + 1, nb) if sm[k] is not None][:5]
        ret = False
        if len(post) >= 3:
            pm = med(post)
            ret = (pm <= peak - max(0.08, 0.4 * (peak - b0)) and
                   pm <= b0 + max(0.15, 0.6 * (peak - b0)))
        ep = [(t, v) for (t, v) in pts if st - w <= t <= en + w and v > b0 + d]
        return {"st": st, "en": en, "peak": peak, "ret": ret,
                "tail": s[1] >= last_nn - 1, "ep": ep}

    infos = [seg_info(s) for s in segs]

    def is_transient(inf):
        # restart-adjacent: a floor reading just before onset, or a long
        # active gap ending at onset; and values decay through the segment.
        st = inf["st"]
        fi = bisect_left(floor_t, st - 4)
        floor_before = fi < len(floor_t) and floor_t[fi] <= st + 1
        prev_act = [ts[i] for i in ai if ts[i] < st]
        gap_before = (st - prev_act[-1]) >= 7 if prev_act else False
        ep = inf["ep"]
        if len(ep) < 4:
            return False
        third = max(1, len(ep) // 3)
        dec = med([v for (_, v) in ep[-third:]]) - med([v for (_, v) in ep[:third]])
        return (floor_before or gap_before) and dec < -0.05

    def refine_mid(inf, level):
        # first reading crossing `level` whose next-3 median also crosses
        lo = inf["st"] - 2 * w
        cand = None
        for j in range(len(pts)):
            t, v = pts[j]
            if t < lo:
                continue
            if v > level:
                nxt = [vv for (_, vv) in pts[j + 1:j + 4]]
                if len(nxt) >= 2 and med(nxt) > level:
                    cand = j
                    break
                if len(nxt) < 2:
                    cand = j
                    break
        if cand is None:
            return min(max(inf["st"], t0), t1)
        t_first = pts[cand][0]
        t_prev = pts[cand - 1][0] if cand > 0 else t_first
        return min(max(0.5 * (t_prev + t_first), t0), t1)

    def refine_rise(inf):
        # a gradual rise first departs from baseline: first reading whose
        # next-5 median exceeds the departure threshold and whose level a
        # week later is still above it (kills brief transients)
        thr = b0 + d
        lo = max(t0, inf["st"] - 10 * w)
        for j in range(len(pts)):
            t, v = pts[j]
            if t < lo:
                continue
            nxt = [vv for (_, vv) in pts[j + 1:j + 6]]
            if len(nxt) >= 3 and med(nxt) > thr:
                a = bisect_left(pt_t, t)
                b = bisect_right(pt_t, t + 7)
                c = bisect_right(pt_t, t + 14)
                wk1 = [vv for (_, vv) in pts[a:b]]
                wk2 = [vv for (_, vv) in pts[b:c]]
                if (len(wk1) < 2 or med(wk1) > thr) and \
                        (len(wk2) < 2 or med(wk2) > thr):
                    t_prev = pts[j - 1][0] if j > 0 else t
                    return min(max(0.5 * (t_prev + t), t0), t1)
        return min(max(inf["st"], t0), t1)

    def shape(inf, e_level):
        # step vs rise: a rise keeps climbing through the end, so the last
        # third must sit above BOTH the first third (overall climb) and the
        # middle third (still climbing late, not just a ramp that settled)
        o = inf["onset"]
        ps = max(t1 - o, 1e-9)
        first = lvl(o, o + ps / 3)
        mid = lvl(o + ps / 3, o + 2 * ps / 3)
        last = lvl(o + 2 * ps / 3, t1)
        if first is None or mid is None or last is None:
            return "step_stable"
        if (last - first > max(0.04, 0.15 * (e_level - b0)) and
                last - mid > max(0.03, 0.06 * (e_level - b0))):
            return "sustained_rise"
        return "step_stable"

    def finalize(inf, e_level):
        # peak then settle well below the peak but above baseline: a spike
        # that recovered only mostly (a step's plateau sits near its peak)
        peak = inf.get("peak")
        if peak is not None:
            if (peak - e_level > max(0.1, 0.5 * (peak - b0)) and
                    e_level - b0 <= max(0.15, 0.5 * (peak - b0))):
                inf["onset"] = refine_mid(inf, 0.5 * (b0 + peak))
                return "spike_recovery", inf["onset"]
        # midpoint crossing first (right for steps); the shape test then
        # uses a clean post-onset window; a rise gets its own onset refine
        inf["onset"] = refine_mid(inf, 0.5 * (b0 + e_level))
        lab = shape(inf, e_level)
        if lab == "sustained_rise":
            inf["onset"] = refine_rise(inf)
        return lab, inf["onset"]

    # ---- 1. persisting change (step / rise) ----
    for inf in infos:
        if not inf["ret"] and not inf["tail"]:
            e_level = lvl(t1 - 0.2 * span, t1)
            if e_level is None:
                e_level = inf["peak"]
            if earlier_level(inf["st"], e_level):
                return "no_change", None
            return finalize(inf, e_level)

    # ---- 2. returning segment: genuine spike? ----
    for inf in infos:
        if inf["ret"] and not inf["tail"]:
            ep = inf["ep"]
            if len(ep) < 4:
                continue
            if max(t for (t, _) in ep) - min(t for (t, _) in ep) < 2:
                continue
            if is_transient(inf):
                continue
            if earlier_level(inf["st"], inf["peak"]):
                continue
            inf["onset"] = refine_mid(inf, 0.5 * (b0 + inf["peak"]))
            return "spike_recovery", inf["onset"]

    # ---- 2b. short spike cluster: too brief for the binned profile ----
    # (a 1-bin elevation is flattened by the median filter, so look at the
    # raw readings: a run above b0+d, multi-day, with recovery after it)
    thr_c = b0 + d
    j = 0
    while j < len(pts):
        if pts[j][1] > thr_c:
            k = j
            while k + 1 < len(pts) and pts[k + 1][1] > thr_c:
                k += 1
            ep = pts[j:k + 1]
            t_first, t_last = ep[0][0], ep[-1][0]
            ndays = len(set(int(t) for (t, _) in ep))
            c_med = med([v for (_, v) in ep])
            before = pts[:j]
            after = pts[k + 1:k + 6]
            third = max(1, len(ep) // 3)
            dec = med([v for (_, v) in ep[:third]]) - med([v for (_, v) in ep[-third:]])
            fi = bisect_left(floor_t, t_first - 4)
            floor_before = fi < len(floor_t) and floor_t[fi] <= t_first + 1
            gap_before = bool(before) and (t_first - before[-1][0]) >= 7
            strong = b0 + max(0.2, 1.5 * d) if len(ep) == 2 else b0 + max(0.12, 1.2 * d)
            if (len(ep) >= 2 and ndays >= 2 and t_last - t_first >= 0.5 and
                    c_med >= strong and
                    len(before) >= 6 and t_first - before[0][0] >= 7 and
                    len(after) >= 3 and
                    med([v for (_, v) in after]) <= b0 + max(0.1, 0.4 * (c_med - b0)) and
                    not ((floor_before or gap_before) and dec > 0.05) and
                    not earlier_level(t_first, max(v for (_, v) in ep))):
                on = refine_mid({"st": t_first, "en": t_last},
                               0.5 * (b0 + max(v for (_, v) in ep)))
                return "spike_recovery", on
            j = k + 1
        else:
            j += 1

    # ---- 3. tail departure: rule C / late change ----
    tails = [inf for inf in infos if inf["tail"]]
    if tails:
        inf = tails[0]
        de = max(0.05, 2.5 * sbin)
        # sustained departure start: first reading above b0+d whose next-3
        # median is too (keeps pre-departure noise out of the tail count)
        dep = None
        for j in range(len(pts)):
            t, v = pts[j]
            if t < inf["st"] - w:
                continue
            if v > b0 + d:
                nxt = [vv for (_, vv) in pts[j + 1:j + 4]]
                if len(nxt) >= 2 and med(nxt) > b0 + d:
                    dep = j
                    break
                if len(nxt) < 2:
                    dep = j
                    break
        if dep is None:
            return "no_change", None
        t_dep = pts[dep][0]
        ep = [(t, v) for (t, v) in pts if t >= t_dep and v > b0 + d]
        if len(ep) <= 1:
            return "no_change", None
        if pts[-1][1] <= b0 + de and pts[-2][1] <= b0 + de:
            return "no_change", None  # decayed back: transient
        e_level = med([v for (_, v) in ep])
        if earlier_level(inf["st"], e_level):
            return "no_change", None
        if 2 <= len(ep) <= 5:
            pre = [ts[i] for i in ai if ts[i] < t_dep]
            t_pre = pre[-1] if pre else t_dep
            if ts[ai[-1]] - 0.5 * (t_pre + t_dep) < 7:
                return "insufficient_data", None
        if len(ep) >= 6 and ts[ai[-1]] - t_dep >= 7:
            return finalize(inf, e_level)
        return "insufficient_data", None

    # ---- 3b. tail scan: a departure at the very end too short for a
    # binned segment (rule C needs only 2-5 elevated readings) ----
    search_from = max(t0, t1 - 30)
    dep = None
    for j in range(len(pts)):
        t, v = pts[j]
        if t < search_from:
            continue
        if v > b0 + d:
            nxt = [vv for (_, vv) in pts[j + 1:j + 4]]
            if len(nxt) >= 2 and med(nxt) > b0 + d:
                dep = j
                break
            if len(nxt) < 2:
                dep = j
                break
    if dep is not None:
        t_dep = pts[dep][0]
        ep = [(t, v) for (t, v) in pts if t >= t_dep and v > b0 + d]
        if len(ep) >= 2:
            de = max(0.05, 2.5 * sbin)
            if not (pts[-1][1] <= b0 + de and pts[-2][1] <= b0 + de):
                e_level = med([v for (_, v) in ep])
                if not earlier_level(t_dep, e_level):
                    if 2 <= len(ep) <= 5:
                        pre = [ts[i] for i in ai if ts[i] < t_dep]
                        t_pre = pre[-1] if pre else t_dep
                        if ts[ai[-1]] - 0.5 * (t_pre + t_dep) < 7:
                            return "insufficient_data", None
                    if len(ep) >= 6 and ts[ai[-1]] - t_dep >= 7:
                        inf = {"st": t_dep, "en": t1, "peak": max(v for (_, v) in ep)}
                        return finalize(inf, e_level)
                    return "insufficient_data", None

    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        label, onset = classify(data["timestamps"], data["values"])
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
