"""margins.py -- the certificates applied to the population matrices themselves, before any sample is drawn.

Part 1: at each date, the upper bound on the least route cost to the pattern's rank and the lower bound on the
least route cost to the other rank, with the calibrated radii of radii.json; the certificate holds at a date when
the first is below the second, and the margin of a cell is the least difference over its dates.  Part 2: the
bounds on the through- and bypass thresholds.  The predictions of DESIGN.md on certification were written from
these margins.  No sample is drawn.  Writes margins.json.
  python3 margins.py
"""
import os
import json

import numpy as np

import mc_core as mc

HERE = os.path.dirname(os.path.abspath(__file__))
RADII = json.load(open(os.path.join(HERE, "radii.json")))["radii"]
out = {"part1": {}, "part2": {}}
for arm, period in (("fast", 8), ("slow", 20)):
    for p in (3, 10):
        for T in (10, 100):
            la, lb = mc.spikes_exchange(T, period)
            S = mc.population(p, la, lb, mc.frame_angles(T))
            w, U = mc.leading(S[None])
            truth = (la < lb).astype(int)
            idx = np.arange(T)
            t1, t2 = mc.lag_turns(U)
            B = mc.forward_pass(t1, t2)[0]
            for K in (10, 100, 1000):
                rho = RADII["p%d_K%d_T%d" % (p, K, T)]
                lb1, ub1, lb2, ub2, res = mc.region_bounds(w, U, rho)
                Bp = mc.forward_pass(ub1, ub2)[0][idx, truth][1:]
                Bm = mc.forward_pass(lb1, lb2)[0][idx, 1 - truth][1:]
                margin = Bm - Bp
                out["part1"]["%s_p%d_T%d_K%d" % (arm, p, T, K)] = {
                    "rho": rho, "population_cost_to_pattern": float(B[idx, truth][1:].max()),
                    "population_cost_to_other_rank": float(B[idx, 1 - truth][1:].min()),
                    "largest_upper_bound_to_pattern": float(Bp.max()), "least_lower_bound_to_other": float(Bm.min()),
                    "worst_date_margin": float(margin.min()), "share_dates_certified": float((margin > 0).mean()),
                    "all_dates_certified": bool((margin > 0).all())}
a = 13.5


def thr(e1, e2):
    B = mc.forward_pass(e1, e2)
    C = mc.backward_pass(e1, e2, target_rank=0)
    return float(B[0, 4, 0]), float(max(B[0, 1, 0], C[0, 1, 0])), float(mc.forward_pass(e1, e2, banned=(1, 0))[0, 4, 0])


for name, th in (("out_and_back", (0, a, 2 * a, a, 0)), ("wobble", (0, a, 0, a, 0))):
    for p in (3, 10):
        S = mc.population(p, np.full(5, 8.0), np.full(5, 4.0), np.array(th, float))
        w, U = mc.leading(S[None])
        t1, t2 = mc.lag_turns(U)
        for K in (10, 100, 1000):
            rho = RADII["p%d_K%d_T5" % (p, K)]
            lb1, ub1, lb2, ub2, res = mc.region_bounds(w, U, rho)
            B, M, A = thr(t1, t2)
            Bm, Mm, Am = thr(lb1, lb2)
            Bp, Mp, Ap = thr(ub1, ub2)
            margin = (Am - Mp) if name == "out_and_back" else (Mm - Ap)
            out["part2"]["%s_p%d_K%d" % (name, p, K)] = {"rho": rho, "B": B, "through": M, "bypass": A, "B_bounds": [Bm, Bp],
                                                        "through_bounds": [Mm, Mp], "bypass_bounds": [Am, Ap],
                                                        "certificate_margin": margin}
json.dump(out, open(os.path.join(HERE, "margins.json"), "w"), indent=1)
for k, v in out["part1"].items():
    print(k, "pattern<=%.1f other>=%.1f margin %.1f certified %.2f" % (v["largest_upper_bound_to_pattern"], v["least_lower_bound_to_other"], v["worst_date_margin"], v["share_dates_certified"]))
for k, v in out["part2"].items():
    print(k, "through", [round(x, 1) for x in v["through_bounds"]], "bypass", [round(x, 1) for x in v["bypass_bounds"]], "B", [round(x, 1) for x in v["B_bounds"]], "margin %.1f" % v["certificate_margin"])
