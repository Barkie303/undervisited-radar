#!/usr/bin/env python3
"""Undervisited Radar: rank the games likeliest to break out.

Reads each snapshot in /input/<id>.in and writes /output/<id>.out with
{"ranked": [...]}: at most 10 eligible games (visits < 25,000) ranked by
their estimated probability of passing 100,000 visits within 30 days.

Method: for every game we estimate a spike-robust current level and a
sustained daily growth rate from its 14 daily counts (one-day spikes that
fade are truncated away), project the next 30 days with growth decaying at
a half-life that lengthens with the game's favorites share and session
length, and turn log(projected/gap) into a probability with a logistic
calibration. The week's platform drift, read from established games,
shifts both the growth projection and the prior. Parameters were fitted
on the kit's 12 practice snapshots. The pick count maximises the expected
points under an exact Poisson-binomial model of the week's breakout
count, so dead weeks return an empty list and viral weeks fill all ten
slots.
"""
import json
import math
import os
import sys

PARAMS = {
    "g_launch": -0.0289, "w_rec": -0.1302, "w2": 0.4075, "a": 1.0097,
    "b": 1.0863, "c": -0.1228, "h0": 11.5164, "hf": 0.0258,
    "hs": 0.0165, "b2": 1.0647, "spike_keep": 0.7719, "alpha": -0.6139,
    "beta": 1.4887, "e_fav": 0.0668, "e_sess": 0.1957, "e_favL": 0.0176,
    "e_sessL": 0.0298, "e_launch": 0.0966, "e_spike": -0.0154, "e_dec": -0.0070,
    "e_mom": 0.0527, "kappa": 1.9477, "hc": -0.0044, "pw": 1.0292,
    "pd": -0.0198, "e_con": 0.0044,
}


def mean(xs):
    return sum(xs) / len(xs) if xs else 0.0


def median(xs):
    if not xs:
        return 0.0
    s = sorted(xs)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def loglin_slope(days):
    if len(days) < 2:
        return 0.0
    mt = mean([t for t, _ in days])
    ml = mean([math.log(v) for _, v in days])
    num = sum((t - mt) * (math.log(v) - ml) for t, v in days)
    den = sum((t - mt) ** 2 for t, _ in days)
    return num / den if den > 0 else 0.0


def fit_level_slope(nz):
    if not nz:
        return 0.0, 0.0
    if len(nz) == 1:
        return float(nz[0][1]), 0.0
    sl = loglin_slope(nz)
    mt = mean([t for t, _ in nz])
    ml = mean([math.log(v) for _, v in nz])
    return math.exp(ml + sl * (nz[-1][0] - mt)), sl


def week_drift(games):
    rs = []
    for g in games:
        if g["visits"] >= 25000:
            d = g["daily_visits"]
            a, b = mean(d[:7]), mean(d[-7:])
            if a > 0 and b > 0:
                rs.append(math.log(b / a) / 7.0)
    return median(rs)


def prep(g):
    d = g["daily_visits"]
    v = g["visits"]
    nz = [(i, x) for i, x in enumerate(d) if x > 0]
    hist = len(nz)
    jump, spike_day = 1.0, -1
    for i in range(1, len(d)):
        if d[i] >= 300 and d[i - 1] >= 10:
            r = d[i] / d[i - 1]
            if r > jump:
                jump, spike_day = r, i
    spike = 0
    if jump >= 3.5 and spike_day > 0:
        if spike_day >= len(d) - 4 or d[-1] <= 0.75 * d[spike_day]:
            spike = 1
    if spike:
        pre = [(i, x) for i, x in nz if i < spike_day]
        Lb = median([x for _, x in pre[-7:]]) if pre else float(d[spike_day])
        _, gs = fit_level_slope(pre)
        gs_rec = gs
    else:
        Lb_fit, gs = fit_level_slope(nz)
        med3 = median([x for _, x in nz[-3:]]) if nz else 0.0
        Lb = math.exp(0.5 * math.log(max(Lb_fit, 0.5))
                      + 0.5 * math.log(max(med3, 0.5))) if nz else 0.0
        rec = [(i, x) for i, x in nz if i >= len(d) - 6]
        gs_rec = loglin_slope(rec) if len(rec) >= 2 else gs
    last7 = mean(d[-7:])
    fit_nz = [(i, x) for i, x in nz if not spike or i < spike_day]
    if len(fit_nz) >= 3:
        sl = loglin_slope(fit_nz)
        mt = mean([t for t, _ in fit_nz])
        ml = mean([math.log(x) for _, x in fit_nz])
        resid = math.sqrt(mean([(math.log(x) - (ml + sl * (t - mt))) ** 2
                                for t, x in fit_nz]))
    else:
        resid = 0.35
    return {
        "id": g["id"], "gap": 100000 - v, "hist": hist,
        "Lb": Lb, "gs": gs, "gs_rec": gs_rec, "spike": spike,
        "fav": g["favorites"] / v if v > 0 else 0.0,
        "sess": g["avg_session_min"], "resid": resid,
        "mom": (d[-1] / last7) if last7 > 0 else 0.0,
        "dec": (gs_rec - gs) if hist >= 7 else 0.0,
    }


def project(f, drift, P):
    shrink = f["hist"] / (f["hist"] + P["kappa"]) if f["hist"] >= 2 else 0.0
    if f["hist"] >= 3:
        g0 = P["w_rec"] * f["gs_rec"] + (1 - P["w_rec"]) * f["gs"]
    elif f["hist"] == 2:
        g0 = P["w2"] * f["gs"] + (1 - P["w2"]) * P["g_launch"]
    else:
        g0 = P["g_launch"]
    g0 = shrink * g0 + (1 - shrink) * drift
    g_start = P["a"] * g0 + P["b"] * drift + P["c"]
    g_start = max(-0.35, min(0.65, g_start))
    h = P["h0"] * math.exp(P["hf"] * (f["fav"] - 0.05) * 10
                           + P["hs"] * (f["sess"] - 13) / 10
                           - P["hc"] * (f["resid"] - 0.3))
    h = max(1.5, min(80.0, h))
    lvl = max(f["Lb"], 0.5)
    if f["spike"]:
        lvl *= P["spike_keep"]
    total = 0.0
    decay = math.log(2) / h
    for t in range(30):
        gt = g_start * math.exp(-decay * t) + P["b2"] * drift
        lvl *= math.exp(max(-0.5, min(0.7, gt)))
        total += lvl
    return total


def prob(f, drift, P):
    proj = project(f, drift, P)
    z = math.log(max(proj, 1.0) / max(f["gap"], 1))
    launch = 1.0 if f["hist"] <= 2 else 0.0
    prior = P["pw"] * math.tanh((drift - P["pd"]) / 0.008)
    logit = (P["alpha"] + P["beta"] * z + prior
             + P["e_fav"] * (f["fav"] - 0.05) * 10
             + P["e_sess"] * (f["sess"] - 13) / 10
             + P["e_favL"] * (f["fav"] - 0.05) * 10 * launch
             + P["e_sessL"] * (f["sess"] - 13) / 10 * launch
             + P["e_launch"] * launch
             + P["e_spike"] * f["spike"]
             + P["e_dec"] * f["dec"] * 5
             + P["e_con"] * (0.3 - f["resid"]) * 3
             + P["e_mom"] * (min(f["mom"], 3.0) - 1.0))
    return 1.0 / (1.0 + math.exp(-max(-30, min(30, logit))))


def rank_weight(i):
    return 1.0 / math.log2(i + 1)


S = [0.0]
for _i in range(1, 31):
    S.append(S[-1] + rank_weight(_i))


def tail_dist(ps):
    """Poisson-binomial distribution of the breakout count, capped at 30."""
    dist = [1.0] + [0.0] * 30
    for p in ps:
        nd = [0.0] * 31
        for b in range(31):
            if dist[b] == 0.0:
                continue
            nd[b] += dist[b] * (1.0 - p)
            nd[min(b + 1, 30)] += dist[b] * p
        dist = nd
    return dist


def pick_count(ps):
    """Choose k (0..10) maximising expected points.

    Points model: a week with no breakouts pays 5 for an empty list; a
    breakout week pays 6 for passing its bar (0.2/0.4/0.6, taken as
    equally likely). Breakout indicators are independent Bernoulli(p_i);
    the top-k hit pattern is enumerated exactly and the remaining games
    enter through their Poisson-binomial count distribution.
    """
    best_k, best_v = 0, -1.0
    for k in range(0, 11):
        if k > len(ps):
            break
        td = tail_dist(ps[k:])
        ev = 0.0
        for mask in range(1 << k):
            pp = 1.0
            num = 0.0
            hits = 0
            for i in range(k):
                if mask & (1 << i):
                    pp *= ps[i]
                    num += rank_weight(i + 1)
                    hits += 1
                else:
                    pp *= 1.0 - ps[i]
            if pp < 1e-12:
                continue
            for bt in range(31):
                if td[bt] < 1e-12:
                    continue
                b = hits + bt
                wgt = pp * td[bt]
                if b == 0:
                    ev += wgt * (5.0 / 6.0 if k == 0 else 0.0)
                elif k > 0:
                    s = num / S[max(k, min(b, 10))]
                    ev += wgt * ((s >= 0.2) + (s >= 0.4) + (s >= 0.6)) / 3.0
        if ev > best_v + 1e-12:
            best_v, best_k = ev, k
    return best_k


def solve(snap):
    games = snap["games"]
    drift = week_drift(games)
    rows = []
    for g in games:
        if g["visits"] >= 25000:
            continue
        f = prep(g)
        rows.append((prob(f, drift, PARAMS), f["id"]))
    rows.sort(key=lambda t: (-t[0], t[1]))
    ps = [p for p, _ in rows]
    k = pick_count(ps)
    return [gid for _, gid in rows[:k]]


def main():
    in_dir = "/input"
    out_dir = "/output"
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(n for n in os.listdir(in_dir) if n.endswith(".in"))
    for name in names:
        cid = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8-sig") as fh:
            snap = json.load(fh)
        ranked = solve(snap)
        with open(os.path.join(out_dir, cid + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps({"ranked": ranked}) + "\n")


if __name__ == "__main__":
    main()
