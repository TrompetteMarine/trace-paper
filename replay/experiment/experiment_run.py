"""experiment_run.py -- the numerical experiment of Section 7, as described in DESIGN.md.

No turn limit is declared: every angle is the value of an optimisation over the dated graph.  Seed sequence
20261203.  Writes experiment_results.json (counts per cell) and experiment_part2_summaries.npz.
  python3 experiment_run.py            run everything (a few minutes)
  python3 experiment_run.py --check    rerun and require both files to be reproduced: structure, counts, labels and
                                       every other integer or string exactly; sums and other floats within a relative
                                       1e-9; the arrays of the five-date pair within 1e-9 degrees
"""
import json
import os
import sys
import time

import numpy as np

import mc_core as mc

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261203
RADII = json.load(open(os.path.join(HERE, "radii.json")))["radii"]
A_DEG = 13.5
CHUNK = 250


def rng_for(*key):
    return np.random.default_rng(np.random.SeedSequence([SEED] + list(key)))


def label_counts(lab, kstar):
    L, K = lab[:, 1:], kstar[:, 1:]
    correct = L == K
    none = L == -1
    wrong = ~correct & ~none
    return {"correct": int(correct.sum()), "wrong": int(wrong.sum()), "none": int(none.sum()),
            "last_correct": int(correct[:, -1].sum()), "last_wrong": int(wrong[:, -1].sum()),
            "last_none": int(none[:, -1].sum()), "all_dates_correct": int(correct.all(axis=1).sum())}


def add(acc, d):
    for k, v in d.items():
        if isinstance(v, dict):
            add(acc.setdefault(k, {}), v)
        else:
            acc[k] = acc.get(k, 0) + v


def auc_less(x, y):
    """P(a draw of x is below a draw of y), ties counted one half."""
    z = np.concatenate([x, y])
    order = np.argsort(z, kind="mergesort")
    ranks = np.empty(len(z))
    ranks[order] = np.arange(1, len(z) + 1)
    zs = z[order]                                           # average ranks over ties
    i = 0
    while i < len(zs):
        j = i
        while j + 1 < len(zs) and zs[j + 1] == zs[i]:
            j += 1
        if j > i:
            ranks[order[i:j + 1]] = (i + j + 2) / 2
        i = j + 1
    u_x = ranks[:len(x)].sum() - len(x) * (len(x) + 1) / 2   # number of (x, y) pairs with x above y
    return float(1 - u_x / (len(x) * len(y)))


def part1_cell(arm, p, T, K, R, law):
    period = {"fast": 8, "slow": 20}[arm]
    la, lb = mc.spikes_exchange(T, period)
    theta = mc.frame_angles(T)
    Sigma = mc.population(p, la, lb, theta)
    rpop = (la < lb).astype(int)
    aline = np.zeros((T, p))
    aline[:, 0], aline[:, 1] = np.cos(theta * mc.DEG), np.sin(theta * mc.DEG)
    m = mc.N_TRIALS * K
    rho = RADII["p%d_K%d_T%d" % (p, K, T)]
    acc, offenders, widths, wrongs, rights = {}, [], [], [], []
    done = chunk_id = 0
    idx = np.arange(T)
    while done < R:
        r = min(CHUNK, R - done)
        rng = rng_for(1, {"fast": 0, "slow": 1}[arm], {"gauss": 0, "t5": 1}[law], p, T, K, chunk_id)
        S, piv = (mc.sample_gaussian if law == "gauss" else mc.sample_t5)(rng, Sigma, r, m)
        w, U = mc.leading(S)
        kstar = np.argmax(np.abs(np.einsum("rtpk,tp->rtk", U, aline)), axis=2)
        t1, t2 = mc.lag_turns(U)
        C = mc.forward_pass(t1, t2)                                   # least route costs, (r, T, 2)
        best, second = C.min(axis=2), C.max(axis=2)
        lab = np.where(np.isfinite(best) & (C[..., 0] != C[..., 1]), np.argmin(C, axis=2), -1)
        lab_end = np.argmin(mc.turns_between(U[:, :1], U)[:, :, 0, :], axis=2)
        eps_lo, eps_hi = best[:, 1:].max(axis=1), second[:, 1:].min(axis=1)
        rec = {"n_rep": r, "n_dates": r * (T - 1),
               "RANK": label_counts(np.zeros((r, T), dtype=int), kstar),
               "END": label_counts(lab_end, kstar),
               "MATCH": label_counts(mc.matching_labels(U), kstar),
               "TRACE": label_counts(lab, kstar)}
        rec["TRACE"].update({"sum_eps_lo": float(eps_lo.sum()), "sum_eps_hi": float(eps_hi.sum()),
                             "lineage_window_nonempty": int((eps_lo < eps_hi).sum()),
                             "sum_last_best": float(best[:, -1].sum()), "sum_last_second": float(second[:, -1].sum())})
        widths.append(second[:, -1] - best[:, -1])
        wrongs.append((lab[:, -1] != kstar[:, -1]) & (lab[:, -1] != -1))
        rights.append(lab[:, -1] == kstar[:, -1])                    # correct labels; a tie (label -1) is neither
        # regions: certificates by the order of bounds
        lb1, ub1, lb2, ub2, res = mc.region_bounds(w, U, rho)
        Cp, Cm = mc.forward_pass(ub1, ub2), mc.forward_pass(lb1, lb2)
        labR = np.where(Cp[..., 0] < Cm[..., 1], 0, np.where(Cp[..., 1] < Cm[..., 0], 1, -1))[:, 1:]
        truth = np.broadcast_to(rpop[None, 1:], labR.shape)
        certified = labR != -1
        false = certified & (labR != truth)
        good = certified & (labR == truth)
        event = (piv <= rho).all(axis=1)
        up_last = Cp[:, -1, rpop[-1]]
        lo_last = Cm[:, -1, 1 - rpop[-1]]
        g = good[:, -1]
        rec["TRACER"] = {"certified_dates": int(good.sum()), "all_dates_certified": int(good.all(axis=1).sum()),
                         "last_certified": int(g.sum()), "sum_last_window_low": float(up_last[g].sum()),
                         "sum_last_window_high": float(lo_last[g].sum()), "event": int(event.sum()),
                         "false_certificates_on_event": int(false[event].sum()),
                         "false_certificates_off_event": int(false[~event].sum()),
                         "dates_with_both_ranks_resolved": int(res.all(axis=2)[:, 1:].sum())}
        for i in np.nonzero(false.any(axis=1) & event)[0]:
            offenders.append([chunk_id, int(i)])
        add(acc, rec)
        done += r
        chunk_id += 1
    widths, wrongs, rights = np.concatenate(widths), np.concatenate(wrongs), np.concatenate(rights)
    # V8 of DESIGN.md: wrong labels against correct ones.  Undecided ties have width zero and belong to neither group.
    acc["TRACE"]["last_window_auc"] = (auc_less(widths[wrongs], widths[rights])
                                       if wrongs.sum() >= 20 and rights.sum() >= 20 else None)
    # As first computed and printed in an earlier version of the paper: ties counted with the correct labels.
    acc["TRACE"]["last_window_auc_with_ties"] = (auc_less(widths[wrongs], widths[~wrongs])
                                                 if wrongs.sum() >= 20 and (~wrongs).sum() >= 20 else None)
    acc.update({"part": 1, "arm": arm, "law": law, "p": p, "T": T, "K": K, "m": m, "rho": rho,
                "share_dates_population_rank_2": float(rpop[1:].mean()), "offenders_on_event": offenders})
    return acc


def thresholds_z(e1, e2):
    B = mc.forward_pass(e1, e2)
    C = mc.backward_pass(e1, e2, target_rank=0)
    return B[:, 4, 0], np.maximum(B[:, 1, 0], C[:, 1, 0]), mc.forward_pass(e1, e2, banned=(1, 0))[:, 4, 0]


def part2_cell(pop, p, K, R):
    theta = np.array({"out_and_back": (0, A_DEG, 2 * A_DEG, A_DEG, 0), "wobble": (0, A_DEG, 0, A_DEG, 0)}[pop], float)
    Sigma = mc.population(p, np.full(5, 8.0), np.full(5, 4.0), theta)
    m = mc.N_TRIALS * K
    rho = RADII["p%d_K%d_T5" % (p, K)]
    acc, summ = {}, []
    done = chunk_id = 0
    while done < R:
        r = min(CHUNK, R - done)
        rng = rng_for(2, {"out_and_back": 0, "wobble": 1}[pop], p, K, chunk_id)
        S, piv = mc.sample_gaussian(rng, Sigma, r, m)
        w, U = mc.leading(S)
        t1, t2 = mc.lag_turns(U)
        summ.append(np.concatenate([t1[:, :, 0, 0], mc.turns_between(U[:, 0], U[:, 4])[:, 0, 0][:, None]], axis=1))
        B, M, A = thresholds_z(t1, t2)
        lb1, ub1, lb2, ub2, res = mc.region_bounds(w, U, rho)
        Bp, Mp, Ap = thresholds_z(ub1, ub2)
        Bm, Mm, Am = thresholds_z(lb1, lb2)
        needed, not_needed = Mp < Am, Ap < Mm
        if pop == "out_and_back":
            order_ok, good, false = M < A, needed, not_needed
        else:
            order_ok, good, false = A < M, not_needed, needed
        event = (piv <= rho).all(axis=1)
        inside = (Bm <= B + 1e-9) & (B <= Bp + 1e-9) & (Mm <= M + 1e-9) & (M <= Mp + 1e-9) & (Am <= A + 1e-9) & (A <= Ap + 1e-9)
        add(acc, {"n_rep": r, "sum_B": float(B.sum()), "sum_B2": float((B ** 2).sum()), "sum_through": float(M.sum()),
                  "sum_bypass": float(A.sum()), "sum_B_lower": float(Bm.sum()), "sum_B_upper": float(Bp.sum()),
                  "order_is_population": int(order_ok.sum()), "order_certified": int(good.sum()),
                  "event": int(event.sum()), "false_certificates_on_event": int(false[event].sum()),
                  "false_certificates_off_event": int(false[~event].sum()),
                  "sample_values_inside_their_bounds": int(inside.sum())})
        done += r
        chunk_id += 1
    acc.update({"part": 2, "population": pop, "p": p, "K": K, "m": m, "rho": rho})
    return acc, np.concatenate(summ)


def run():
    cells, summaries = [], {}
    t0 = time.time()
    for arm in ("fast", "slow"):
        for p in (3, 10):
            for T in (10, 100):
                for K in (10, 100, 1000):
                    cells.append(part1_cell(arm, p, T, K, 2000, "gauss"))
    for p in (3, 10):
        for K, R in ((100, 500), (1000, 200)):
            cells.append(part1_cell("fast", p, 10, K, R, "t5"))
    for pop in ("out_and_back", "wobble"):
        for p in (3, 10):
            for K in (10, 100, 1000):
                rec, s = part2_cell(pop, p, K, 2000)
                cells.append(rec)
                summaries["%s_p%d_K%d" % (pop, p, K)] = s
    return {"script": "experiment_run.py", "seed": SEED, "cells": cells}, summaries, time.time() - t0


def differs(a, b, where="", rel=1e-9, seen=None):
    """Where two parsed JSON values first differ, or None.  Structure, strings, integers and booleans must be equal;
    two floats may differ by a relative 1e-9.  seen collects the relative differences of the floats that differ."""
    if isinstance(a, dict) and isinstance(b, dict):
        if a.keys() != b.keys():
            return "%s: keys differ" % where
        return next((d for d in (differs(a[k], b[k], "%s/%s" % (where, k), rel, seen) for k in a) if d), None)
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return "%s: lengths differ" % where
        return next((d for d in (differs(x, y, "%s/%d" % (where, i), rel, seen) for i, (x, y) in enumerate(zip(a, b))) if d), None)
    if isinstance(a, float) and isinstance(b, float):
        if a == b:
            return None
        gap = abs(a - b) / max(abs(a), abs(b))
        if seen is not None:
            seen.append(gap)
        return None if gap <= rel else "%s: %r stored, %r computed" % (where, a, b)
    return None if type(a) is type(b) and a == b else "%s: %r stored, %r computed" % (where, a, b)


if __name__ == "__main__":
    res, summaries, secs = run()
    res = json.loads(json.dumps(res))
    path = os.path.join(HERE, "experiment_results.json")
    if "--check" in sys.argv:
        seen = []
        d = differs(json.load(open(path)), res, seen=seen)
        if d:
            sys.exit("experiment_results.json differs from what this script computes at " + d)
        stored = np.load(os.path.join(HERE, "experiment_part2_summaries.npz"))
        if sorted(stored.files) != sorted(summaries):
            sys.exit("experiment_part2_summaries.npz: the arrays' names differ")
        worst = 0.0
        for k in stored.files:
            x, y = stored[k], np.asarray(summaries[k])
            if x.shape != y.shape or x.dtype != y.dtype:
                sys.exit("experiment_part2_summaries.npz: shape or type of %s differs" % k)
            worst = max(worst, float(np.abs(x - y).max()))
        if worst > 1e-9:
            sys.exit("experiment_part2_summaries.npz differs from what this script computes by %.3g degrees" % worst)
        print("experiment_results.json reproduced (%d floats differ, by a relative %.1e at most); %d arrays of the "
              "five-date pair reproduced (largest difference %.1e degrees)"
              % (len(seen), max(seen, default=0.0), len(stored.files), worst))
    else:
        json.dump(res, open(path, "w"), indent=1)
        np.savez_compressed(os.path.join(HERE, "experiment_part2_summaries.npz"), **summaries)
        print("cells: %d; seconds: %.0f" % (len(res["cells"]), secs))
