"""experiment_score.py -- scores the predictions of DESIGN.md on experiment_results.json and
experiment_part2_summaries.npz.  Written, and its hash recorded, before the experiment was run.  Writes
experiment_scores.json and experiment_tables.md.
  python3 experiment_score.py
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
res = json.load(open(os.path.join(HERE, "experiment_results.json")))
summ = np.load(os.path.join(HERE, "experiment_part2_summaries.npz"))
arith = json.load(open(os.path.join(HERE, "margins.json")))
cells = res["cells"]
P1 = [c for c in cells if c["part"] == 1 and c["law"] == "gauss"]
T5 = [c for c in cells if c["part"] == 1 and c["law"] == "t5"]
P2 = [c for c in cells if c["part"] == 2]
A_DEG = 13.5


def name(c):
    if c["part"] == 1:
        return "%s N=%d T=%d K=%d%s" % (c["arm"], c["p"], c["T"], c["K"], "" if c["law"] == "gauss" else " t5")
    return "%s N=%d K=%d" % (c["population"], c["p"], c["K"])


def margin(c):
    if c["part"] == 1:
        return arith["part1"]["%s_p%d_T%d_K%d" % (c["arm"], c["p"], c["T"], c["K"])]["worst_date_margin"]
    return arith["part2"]["%s_p%d_K%d" % (c["population"], c["p"], c["K"])]["certificate_margin"]


def check(pairs, rule):
    bad = [(n, round(v, 4)) for n, v in pairs if not rule(v)]
    vals = [v for _, v in pairs]
    return {"held": not bad, "failing": bad, "min": round(min(vals), 4), "max": round(max(vals), 4), "n": len(pairs)}


def rate(c, proc, key, denom="n_dates"):
    return c[proc][key] / c[denom]


S = {}
S["V1"] = check([(name(c), (c["TRACER"]["event"] if c["part"] == 1 else c["event"]) / c["n_rep"]) for c in P1 + P2],
                lambda v: 0.93 <= v <= 0.97)
f_on = sum((c["TRACER"] if c["part"] == 1 else c)["false_certificates_on_event"] for c in cells)
f_off = sum((c["TRACER"] if c["part"] == 1 else c)["false_certificates_off_event"] for c in cells)
S["V2"] = {"held": f_on == 0, "false_certificates_on_event": f_on, "false_certificates_off_event": f_off}
S["V3 high"] = check([(name(c), rate(c, "TRACER", "all_dates_certified", "n_rep")) for c in P1 if margin(c) > 5], lambda v: v >= 0.90)
S["V3 low"] = check([(name(c), rate(c, "TRACER", "all_dates_certified", "n_rep")) for c in P1 if margin(c) < -5], lambda v: v <= 0.05)
S["V4 high"] = check([(name(c), c["order_certified"] / c["n_rep"]) for c in P2 if margin(c) > 5], lambda v: v >= 0.90)
S["V4 low"] = check([(name(c), c["order_certified"] / c["n_rep"]) for c in P2 if margin(c) < -5], lambda v: v <= 0.05)
easy = lambda c: c["arm"] == "fast" or c["K"] >= 100
hard = lambda c: c["arm"] == "slow" and c["K"] == 10
S["V5a"] = check([(name(c), rate(c, "TRACE", "wrong")) for c in P1 if easy(c)], lambda v: v <= 0.002)
S["V5b"] = check([(name(c), rate(c, "TRACE", "last_wrong", "n_rep")) for c in P1 if hard(c) and c["T"] == 10], lambda v: 0.003 <= v <= 0.03)
S["V5c"] = check([(name(c), rate(c, "TRACE", "last_wrong", "n_rep")) for c in P1 if hard(c) and c["T"] == 100], lambda v: 0.05 <= v <= 0.16)
S["V6a"] = check([(name(c), rate(c, "MATCH", "wrong")) for c in P1 if easy(c)], lambda v: v <= 0.01)
S["V6b"] = check([(name(c), rate(c, "MATCH", "last_wrong", "n_rep") - (0.03 if c["T"] == 10 else 0.30)) for c in P1 if hard(c)], lambda v: v >= 0.0)
S["V7"] = check([(name(c), rate(c, "MATCH", "last_wrong", "n_rep") - rate(c, "TRACE", "last_wrong", "n_rep")) for c in P1 if hard(c)], lambda v: v > 0.0)
S["V8"] = check([(name(c), c["TRACE"]["last_window_auc"] if c["TRACE"]["last_window_auc"] is not None else -1.0) for c in P1 if hard(c) and c["T"] == 100], lambda v: v >= 0.65)
S["V9"] = check([(name(c), rate(c, "END", "correct")) for c in P1 if c["T"] == 100 and c["K"] >= 100], lambda v: 0.44 <= v <= 0.54)
S["V10"] = check([(name(c), rate(c, "RANK", "wrong") - c["share_dates_population_rank_2"]) for c in P1 if c["K"] >= 100], lambda v: abs(v) <= 0.02)
lo = {(c["arm"], c["p"], c["T"], c["K"]): c["TRACE"]["sum_eps_lo"] / c["n_rep"] for c in P1}
S["V11a"] = check([("%s N=%d T=%d" % k, min(lo[k + (10,)] - lo[k + (100,)], lo[k + (100,)] - lo[k + (1000,)]))
                   for k in sorted({q[:3] for q in lo})], lambda v: v > 0.0)
S["V11b"] = check([("%s N=%d T=%d K=1000" % k[:3], lo[k] - (12.0 if k[0] == "fast" else 15.0)) for k in sorted(lo) if k[3] == 1000], lambda v: v < 0.0)


def auc(x, y):
    z = np.concatenate([x, y])
    r = np.empty(len(z))
    r[np.argsort(z, kind="mergesort")] = np.arange(1, len(z) + 1)
    return float((r[:len(x)].sum() - len(x) * (len(x) + 1) / 2) / (len(x) * len(y)))


LABS = ("turn 1-2", "turn 2-3", "turn 3-4", "turn 4-5", "endpoint turn")
aucs, oracle = [], {}
for p in (3, 10):
    for K in (10, 100, 1000):
        x, y = summ["out_and_back_p%d_K%d" % (p, K)], summ["wobble_p%d_K%d" % (p, K)]
        for i, lab in enumerate(LABS):
            aucs.append(("N=%d K=%d %s" % (p, K, lab), auc(x[:, i], y[:, i])))
        f = lambda t: (t[:, 0] - A_DEG) * (t[:, 1] - A_DEG) + (t[:, 2] - A_DEG) * (t[:, 3] - A_DEG) > 0
        oracle["N=%d K=%d" % (p, K)] = float(((~f(x)).mean() + f(y).mean()) / 2)
S["W1"] = check(aucs, lambda v: 0.47 <= v <= 0.53)
S["W2a"] = check(list(oracle.items()), lambda v: 0.70 <= v <= 0.82)
S["W2b"] = check([("N=%d" % p, oracle["N=%d K=1000" % p] - oracle["N=%d K=10" % p]) for p in (3, 10)], lambda v: abs(v) <= 0.05)
S["W3"] = check([(name(c), c["order_is_population"] / c["n_rep"] - (0.95 if c["K"] == 10 else 0.999)) for c in P2], lambda v: v >= 0.0)
S["C1"] = check([(name(c), c["TRACER"]["event"] / c["n_rep"]) for c in T5], lambda v: v <= 0.80)
S["bounds_contain_sample_values"] = all(c["sample_values_inside_their_bounds"] == c["n_rep"] for c in P2)
json.dump({"scores": S, "oracle_accuracy": oracle, "auc": dict(aucs)}, open(os.path.join(HERE, "experiment_scores.json"), "w"), indent=1)

f3 = lambda v: "%.3f" % v
f1 = lambda v: "%.1f" % v
L = ["# The numerical experiment: tables (written by experiment_score.py from experiment_results.json)", "",
     "## Part 1. Share of dates 1 to T-1 with a wrong label; in brackets, share of replications wrong at the last date", "",
     "| cell | RANK | END | MATCH | TRACE | TRACE every date correct | MATCH every date correct |", "|---|---|---|---|---|---|---|"]
for c in P1 + T5:
    d, n = c["n_dates"], c["n_rep"]
    L.append("| %s | %s (%s) | %s (%s) | %s (%s) | %s (%s) | %s | %s |" % (
        name(c), f3(c["RANK"]["wrong"] / d), f3(c["RANK"]["last_wrong"] / n), f3(c["END"]["wrong"] / d), f3(c["END"]["last_wrong"] / n),
        f3(c["MATCH"]["wrong"] / d), f3(c["MATCH"]["last_wrong"] / n), f3(c["TRACE"]["wrong"] / d), f3(c["TRACE"]["last_wrong"] / n),
        f3(c["TRACE"]["all_dates_correct"] / n), f3(c["MATCH"]["all_dates_correct"] / n)))
L += ["", "## Part 1. The angles from the optimisation, and the certificates", "",
      "Population values: least limit to carry the name to every date 5 degrees; least limit at which a second loading is reached 80 degrees.", "",
      "| cell | mean least limit (max over dates) | mean limit of a second loading (min over dates) | lineage window non-empty | last-date window AUC | dates certified | every date certified | mean certified window, last date | margin on population | event | false on / off |",
      "|---|---|---|---|---|---|---|---|---|---|---|"]
for c in P1 + T5:
    d, n, R, Tr = c["n_dates"], c["n_rep"], c["TRACER"], c["TRACE"]
    win = "[%s, %s)" % (f1(R["sum_last_window_low"] / R["last_certified"]), f1(R["sum_last_window_high"] / R["last_certified"])) if R["last_certified"] else "none"
    L.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %d / %d |" % (
        name(c), f1(Tr["sum_eps_lo"] / n), f1(Tr["sum_eps_hi"] / n), f3(Tr["lineage_window_nonempty"] / n),
        "" if Tr["last_window_auc"] is None else f3(Tr["last_window_auc"]), f3(R["certified_dates"] / d), f3(R["all_dates_certified"] / n),
        win, "" if c["law"] != "gauss" else f1(margin(c)), f3(R["event"] / n), R["false_certificates_on_event"], R["false_certificates_off_event"]))
changed = [(name(c), c["TRACE"]["last_window_auc"], c["TRACE"]["last_window_auc_with_ties"]) for c in P1
           if c["TRACE"]["last_window_auc"] is not None and c["TRACE"]["last_window_auc"] != c["TRACE"]["last_window_auc_with_ties"]]
L += ["", "Last-date window AUC: wrong labels against correct ones, as V8 states. A tie of the two least costs gives no "
      "label and is in neither group. As first computed, with ties counted among the correct labels: "
      + "; ".join("%s %s (now %s)" % (k, f3(w), f3(v)) for k, v, w in changed) + "."]
L += ["", "## Part 2. The five-date pair", "",
      "| cell | mean least route cost | mean bounds on it | mean through | mean bypass | order of M and A = population's | order certified | margin on population | event | false on / off |",
      "|---|---|---|---|---|---|---|---|---|---|"]
for c in P2:
    n = c["n_rep"]
    L.append("| %s | %.2f | [%.1f, %.1f] | %.2f | %.2f | %s | %s | %s | %s | %d / %d |" % (
        name(c), c["sum_B"] / n, c["sum_B_lower"] / n, c["sum_B_upper"] / n, c["sum_through"] / n, c["sum_bypass"] / n,
        f3(c["order_is_population"] / n), f3(c["order_certified"] / n), f1(margin(c)), f3(c["event"] / n),
        c["false_certificates_on_event"], c["false_certificates_off_event"]))
L += ["", "## Part 2. The summaries: AUC between the two populations, and the oracle classifier", "",
      "| cell | turn 1-2 | turn 2-3 | turn 3-4 | turn 4-5 | endpoint turn | oracle accuracy |", "|---|---|---|---|---|---|---|"]
ad = dict(aucs)
for p in (3, 10):
    for K in (10, 100, 1000):
        k = "N=%d K=%d" % (p, K)
        L.append("| %s | %s | %s |" % (k, " | ".join(f3(ad["%s %s" % (k, lab)]) for lab in LABS), f3(oracle[k])))
L += ["", "## Predictions", "", "| | held | n | min | max | failing |", "|---|---|---|---|---|---|"]
for k, v in S.items():
    if isinstance(v, dict) and "n" in v:
        L.append("| %s | %s | %d | %s | %s | %s |" % (k, "yes" if v["held"] else "NO", v["n"], v["min"], v["max"], "; ".join("%s: %s" % b for b in v["failing"])))
    elif isinstance(v, dict):
        L.append("| %s | %s | | | | on event %d, off event %d |" % (k, "yes" if v["held"] else "NO", v["false_certificates_on_event"], v["false_certificates_off_event"]))
    else:
        L.append("| %s | %s | | | | |" % (k, "yes" if v else "NO"))
open(os.path.join(HERE, "experiment_tables.md"), "w").write("\n".join(L) + "\n")
print("\n".join(L[L.index("## Predictions"):]))
