"""geometry.py -- route lengths, tie margins and base rates (Sections 3, 5 and 8; Supplement S2).

  * Least length (sum of turns) over the routes from f to y whose cost is at most a limit, by a shortest-path pass
    on the admissible graph, against the direct turn turn(f, y): the crossing at 20 degrees, and the Treasury main
    design at its least route cost and at 30 degrees. Every route length is at least the direct turn (the turn
    is a metric on lines) and at most the number of steps times the route cost (Supplement S2.2).
  * Tie margins of ranks 1 and 2 at every adjacent step of the crossing (Proposition S2): the shape distance
    d_H = (1/2) log(mu_max/mu_min) of Sigma_i^{-1/2} Sigma_j Sigma_i^{-1/2}, the margin
    m = (ell(Sigma_i) + ell(Sigma_j))/2 - d_H with ell the log-gap, and the least log-gap g on the geodesic
    Sigma_i^{1/2} (Sigma_i^{-1/2} Sigma_j Sigma_i^{-1/2})^t Sigma_i^{1/2}; the least extra length a path from
    Sigma_i to Sigma_j needs to pass through a tie of the two ranks lies in [max(m, 0), g].
  * The turn bound at the exchange step: following rank 1 from visit 7 to visit 8 means a turn of 89 degrees; a
    path of length r whose gaps stay at least g turns a line by at most r / (2 sinh(g/2)) radians, so a path of
    length d_H can make that turn only if the gap falls to 2 asinh(d_H / (2 x 89 degrees in radians)) or below.
  * Base rates (Supplement S2.6): P(turn(u, v) <= eps) for a uniformly distributed line u in p dimensions,
    the integral of c_p sin^{p-2} over [0, eps], at p = 3 and p = 10.
Plain Python 3 and NumPy (no SciPy). Writes replay/geometry_out.json and data/crossing13_margins.tex (Table S2);
--check compares both with the files.
Run from the archive's top folder: python3 replay/geometry.py [--check]
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cases  # noqa: E402
import trailcore as tc  # noqa: E402


def least_length(lines, T, L, f, y, eps):
    V, E = tc.graph(lines, T, L)
    dist = {v: math.inf for v in V}
    pred = {}
    dist[f] = 0.0
    for v in V:
        if dist[v] == math.inf:
            continue
        for (a, b), w in E.items():
            if a == v and w <= eps and dist[a] + w < dist[b]:
                dist[b], pred[b] = dist[a] + w, a
    path = [y]
    while path[-1] != f:
        path.append(pred[path[-1]])
    return dist[y], path[::-1]


def _sqrtm(M, power=0.5):
    w, V = np.linalg.eigh((M + M.T) / 2)
    return V @ np.diag(w ** power) @ V.T


def dH(A, B):
    Ai = _sqrtm(A, -0.5)
    mu = np.linalg.eigvalsh(Ai @ B @ Ai)
    return 0.5 * math.log(mu.max() / mu.min())


def ell(X, k):
    w = np.sort(np.linalg.eigvalsh((X + X.T) / 2))[::-1]
    return math.log(w[k - 1] / w[k])


def geodesic(A, B):
    Ah, Ai = _sqrtm(A, 0.5), _sqrtm(A, -0.5)
    w, V = np.linalg.eigh(Ai @ B @ Ai)
    return lambda t: Ah @ (V @ np.diag(w ** t) @ V.T) @ Ah


def least_gap(A, B, k):
    """Least log-gap of ranks k, k+1 on the geodesic: a grid of 4001 points, then golden-section refinement."""
    G = geodesic(A, B)
    ts = np.linspace(0, 1, 4001)
    vals = [ell(G(t), k) for t in ts]
    i = int(np.argmin(vals))
    a, b = ts[max(i - 1, 0)], ts[min(i + 1, 4000)]
    gr = (math.sqrt(5) - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    for _ in range(200):
        if ell(G(c), k) < ell(G(d), k):
            b, d = d, c
            c = b - gr * (b - a)
        else:
            a, c = c, d
            d = a + gr * (b - a)
    return min(vals[i], ell(G((a + b) / 2), k))


def base_rate(p, eps_deg, n=200000):
    """P(turn <= eps) for a uniform line in R^p: integral of c sin^(p-2) on [0, eps], Simpson's rule."""
    c = 2 * math.gamma(p / 2) / (math.gamma((p - 1) / 2) * math.gamma(0.5))
    x = np.linspace(0, math.radians(eps_deg), 2 * n + 1)
    fx = c * np.sin(x) ** (p - 2)
    h = x[1] - x[0]
    return float(h / 3 * (fx[0] + fx[-1] + 4 * fx[1:-1:2].sum() + 2 * fx[2:-1:2].sum()))


def run():
    out = {}
    S = cases.crossing13()
    lines, _ = tc.lines_of(S)
    ll, path = least_length(lines, 13, 2, (1, 1), (13, 2), 20.0)
    out['crossing'] = {'least_length_20': ll, 'path': ['%d:%d' % v for v in path],
                       'direct': tc.turn(lines[(1, 1)], lines[(13, 2)])}
    names, ST = cases.treasury()
    lt, _ = tc.lines_of(ST)
    th = tc.thresholds(lt, 13, 2, (1, 1), (13, 1), 20.0)
    B = th['B_fy']
    rows = {}
    for lim in (B + 1e-9, 30.0):
        L_, p_ = least_length(lt, 13, 2, (1, 1), (13, 1), lim)
        rows['%.4f' % lim] = {'least_length': L_, 'path': ['%s:%d' % (names[v[0] - 1], v[1]) for v in p_],
                              'steps': len(p_) - 1}
    out['treasury'] = {'B': B, 'direct': tc.turn(lt[(1, 1)], lt[(13, 1)]), 'least': rows}
    for key, r in rows.items():
        assert out['treasury']['direct'] <= r['least_length'] <= r['steps'] * float(key) + 1e-9
    margins = []
    for i in range(12):
        A_, B_ = S[i], S[i + 1]
        d = dH(A_, B_)
        m = (ell(A_, 1) + ell(B_, 1)) / 2 - d
        g = least_gap(A_, B_, 1)
        assert m <= g + 1e-12
        margins.append({'step': '%d-%d' % (i + 1, i + 2), 'dH': d, 'm': m, 'g': g})
    out['crossing_margins'] = margins
    d78 = margins[6]['dH']
    turn78 = tc.turn(lines[(7, 1)], lines[(8, 1)])
    out['rank1_follow_7_8'] = {'turn_deg': turn78, 'dH': d78,
                               'gap_needed': 2 * math.asinh(d78 / (2 * math.radians(turn78)))}
    out['base_rates'] = {'p3_eps20': base_rate(3, 20.0), 'p10_eps20': base_rate(10, 20.0),
                         'p10_direct': base_rate(10, out['treasury']['direct']),
                         'p3_eps20_closed_form': 1 - math.cos(math.radians(20))}
    assert abs(out['base_rates']['p3_eps20'] - out['base_rates']['p3_eps20_closed_form']) < 1e-12
    return out


def clean(o):
    if isinstance(o, float):
        return 'inf' if o == math.inf else float('%.10g' % o)
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    return o


def margin_rows(res):
    out = []
    for r in res['crossing_margins']:
        a, b = r['step'].split('-')
        out.append('%s to %s & %.4f & %.5f & %.4f \\\\' % (a, b, r['dH'], r['m'], r['g']))
    return '\n'.join(out) + '\n'


if __name__ == '__main__':
    res = clean(run())
    path = os.path.join(HERE, 'geometry_out.json')
    rows = margin_rows(res)
    tpath = os.path.join(HERE, '..', 'data', 'crossing13_margins.tex')
    if '--check' in sys.argv:
        assert open(tpath).read() == rows, 'data/crossing13_margins.tex differs'
    if '--check' in sys.argv:
        assert json.load(open(path)) == json.loads(json.dumps(res)), 'geometry_out.json differs'
        print('check: geometry_out.json reproduced')
    else:
        with open(path, 'w') as fh:
            json.dump(res, fh, indent=1)
        with open(tpath, 'w') as fh:
            fh.write(rows)
        print(json.dumps({k: v for k, v in res.items() if k != 'crossing_margins'}, indent=1))
        for r in res['crossing_margins']:
            print('%-6s dH %.5f  m %+.6f  g %.6f' % (r['step'], r['dH'], r['m'], r['g']))
