"""datadriven.py -- the angles of the method as values of optimisations (Sections 2, 4, 5 and 6; Supplement).

No turn limit is declared anywhere. For a founder f and a visit cap, the least route cost c(v) of a vertex v is the
least turn limit at which an eigentrail from f reaches v. At a date j, eps*_j is the least and eps**_j the second
least of the costs of that date's vertices: at every limit in [eps*_j, eps**_j) the founder has exactly one
descendant at date j. The window of the lineage is [max_j eps*_j, min_j eps**_j). For a target y and an interior
vertex z, z is compulsory at exactly the limits in [M_z, A_z).

This script computes these quantities with the paper's own routines (trailcore.py) on
  * the constructed crossing, for visit caps 1, 2 and 3, its reflection (cap 2), and its rotation at visit 11;
  * the five-date pair of Section 5, "out and back" and "wobble", at a = 13.5 and a = 22.5 degrees, in the plane
    and with a third variable;
  * the thirteen Treasury blocks (Supplement), main design;
and, on the crossing, the exterior log-gap of the followed loading at every visit (Figure 2) and the chance that a
uniformly random line lies within the least route cost of a given line (Section 9);
and reads, from the stored scan of uncertain13_out.json, the radii at which the order of the bounds on the two
thresholds of visit 12's second loading is certified (upper bound on M below lower bound on A).

Plain Python 3 with NumPy. Writes replay/datadriven_out.json; --check compares with it.
Run from the archive's top folder: python3 replay/datadriven.py [--check]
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

INF = math.inf


def r9(x):
    return None if x == INF else round(float(x), 9)


def windows(S, cap, f):
    """Least route cost of every vertex, and for every date after the founder's what Proposition 1 gives: the
    carried loading with its window when the least cost is finite and attained once; 'tied', with the ranks that
    tie and no carried rank, when it is attained twice; 'unreachable' when no vertex of the date has a finite cost.
    Compare costs at the reported precision (nine decimal places in degrees). A date with one line has an
    infinite second cost."""
    lines, _ = tc.lines_of(S)
    T = len(S)
    V, E = tc.graph(lines, T, cap)
    B = tc.forward(V, E, f)
    dates, los, his = [], [], []
    for j in range(f[0] + 1, T + 1):
        costs = sorted((round(B[v], 9), v[1]) for v in V if v[0] == j)
        lo = costs[0][0] if costs else INF
        hi = costs[1][0] if len(costs) > 1 else INF
        status = 'unreachable' if lo == INF else 'tied' if lo == hi else 'carried'
        dates.append({'date': j, 'rank': costs[0][1] if status == 'carried' else None, 'lo': r9(lo), 'hi': r9(hi),
                      'status': status, 'tied_ranks': [k for c, k in costs if c == lo] if status == 'tied' else []})
        los.append(lo)
        his.append(hi)
    wlo, whi = max(los), min(his)
    turns = sorted(set(round(w, 9) for w in E.values()))
    return {'cap': cap, 'dates': dates, 'ranks': [d['rank'] for d in dates], 'window': [r9(wlo), r9(whi)],
            'window_nonempty': wlo < whi, 'eligible_edges': len(E), 'distinct_turns': turns}, (lines, V, E, B)


def family(S, cap, f, y):
    """Thresholds of every interior vertex for the target y; the limit passed to trailcore is not used here."""
    lines, _ = tc.lines_of(S)
    res = tc.thresholds(lines, len(S), cap, f, y, 0.0)
    rows = [{'v': '%d:%d' % (r['date'], r['rank']), 'M': r9(r['M']), 'A': r9(r['A'])} for r in res['rows']]
    needed = [r for r in rows if r['M'] is not None and (r['A'] is None or r['M'] < r['A'] - 1e-9)]
    return {'B': r9(res['B_fy']), 'direct': r9(tc.turn(lines[f], lines[y])), 'rows': rows,
            'needed': needed, 'route': ['%d:%d' % v for v in tc.route(lines, len(S), cap, f, y)]}


def admissible_counts(E, limits):
    return {('%g' % e): sum(1 for w in E.values() if w <= e + 1e-9) for e in limits}


def planar(thetas, p):
    """Covariances whose two leading lines lie in the plane of the first two coordinates at the given angles."""
    out = []
    for th in thetas:
        t = math.radians(th)
        R = np.eye(p)
        R[:2, :2] = [[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]]
        lam = [4.0, 2.0] + [1.0] * (p - 2)
        out.append(cases.sym(R @ np.diag(lam) @ R.T))
    return np.array(out)


def five(a, p):
    res = {}
    for name, th in (('out_and_back', (0, a, 2 * a, a, 0)), ('wobble', (0, a, 0, a, 0))):
        S = planar(th, p)
        fam = family(S, 2, (1, 1), (5, 1))
        z = [r for r in fam['rows'] if r['v'] == '2:1'][0]
        w, _ = windows(S, 2, (1, 1))
        lines, _ = tc.lines_of(S)
        adj = [round(abs(float(lines[(i, 1)] @ lines[(i + 1, 1)])), 12) for i in range(1, 5)]
        eig = [[round(float(x), 12) for x in sorted(np.linalg.eigvalsh(M), reverse=True)] for M in S]
        res[name] = {'B': fam['B'], 'M_2:1': z['M'], 'A_2:1': z['A'], 'direct': fam['direct'],
                     'window': w['window'], 'adjacent_overlaps': adj, 'eigenvalues': eig,
                     'skip_1_3': r9(tc.turn(lines[(1, 1)], lines[(3, 1)]))}
    same = (res['out_and_back']['adjacent_overlaps'] == res['wobble']['adjacent_overlaps']
            and res['out_and_back']['eigenvalues'] == res['wobble']['eigenvalues']
            and res['out_and_back']['direct'] == res['wobble']['direct'])
    res['summaries_equal'] = bool(same)
    return res


def base_rate(p, deg):
    """Probability that a uniformly random line of R^p lies within deg degrees of a given line."""
    t = np.linspace(0.0, math.pi / 2, 400001)
    w = np.sin(t) ** (p - 2)
    c = np.concatenate([[0.0], np.cumsum((w[1:] + w[:-1]) / 2 * np.diff(t))])
    return float(np.interp(math.radians(deg), t, c) / c[-1])


def run():
    out = {}
    S = cases.crossing13()
    f, y = (1, 1), (13, 2)
    cr = {}
    for cap in (1, 2, 3):
        w, (lines, V, E, B) = windows(S, cap, f)
        fam = family(S, cap, f, y)
        w['family'] = {'B': fam['B'], 'direct': fam['direct'], 'needed': fam['needed'], 'route': fam['route'],
                       'followed': [r for r in fam['rows'] if r['v'] in
                                    ['%d:1' % i for i in range(2, 8)] + ['%d:2' % i for i in range(8, 13)]]}
        if cap == 2:
            w['admissible'] = admissible_counts(E, [fam['B'], 20.0, 25.999])
            above = [t for t in w['distinct_turns'] if t > fam['B'] + 1e-9]
            w['next_turn_above_B'] = above[0]
            w['costs'] = {'%d:%d' % v: r9(B[v]) for v in V}
        cr['cap%d' % cap] = w
    lines, vals = tc.lines_of(S)
    cr['turn_9_11'] = r9(tc.turn(lines[(9, 2)], lines[(11, 2)]))
    gaps = []
    for (i, k) in [(i, 1) for i in range(1, 8)] + [(i, 2) for i in range(8, 14)]:
        g = []
        if k > 1:
            g.append(math.log(vals[(i, k - 1)] / vals[(i, k)]))
        if k < 3:
            g.append(math.log(vals[(i, k)] / vals[(i, k + 1)]))
        gaps.append(r9(min(g)))
    cr['followed_log_gaps'] = gaps                    # exterior log-gap of the followed loading, visits 1 to 13
    Bc = cr['cap2']['family']['B']
    out['base_rates'] = {'angle': Bc, 'p3': r9(base_rate(3, Bc)), 'p10': float('%.6g' % base_rate(10, Bc))}
    assert abs(out['base_rates']['p3'] - (1 - math.cos(math.radians(Bc)))) < 1e-9
    out['crossing'] = cr

    # the controlled change at one matrix: visit 11 rotated by phi (Supplement S5), on a grid of 0.25 degrees
    rot = []
    for q in range(-4, 201):
        phi = q / 4.0
        z = [r for r in family(cases.crossing13(phi), 2, f, y)['rows'] if r['v'] == '12:2'][0]
        assert abs(z['M'] - 14.0) < 1e-8 and abs(z['A'] - max(1.0 + phi, 26.0 - phi)) < 1e-8, (phi, z)
        rot.append({'phi': phi, 'M': z['M'], 'A': z['A']})
    flat = [r['phi'] for r in rot if r['A'] <= r['M'] + 1e-8]
    out['rotation'] = {'grid': [rot[0]['phi'], rot[-1]['phi'], 0.25], 'formula_holds': True,
                       'margin_at_8': r9([r for r in rot if r['phi'] == 8.0][0]['A'] - 14.0),
                       'not_needed': [min(flat), max(flat)]}

    Sf, _ = cases.flip13()
    w, _ = windows(Sf, 2, f)
    fam = family(Sf, 2, f, y)
    w['family'] = {'B': fam['B'], 'direct': fam['direct'], 'needed': fam['needed'], 'route': fam['route'],
                   'rows_11_12': [r for r in fam['rows'] if r['v'] in ('11:2', '12:2')]}
    out['reflected'] = w

    out['five'] = {('a%g_p%d' % (a, p)): five(a, p) for a in (13.5, 22.5) for p in (2, 3)}

    names, St = cases.treasury()
    w, _ = windows(St, 2, (1, 1))
    fam = family(St, 2, (1, 1), (13, 1))
    w['blocks'] = names
    w['family'] = {'B': fam['B'], 'direct': fam['direct'], 'route': fam['route'],
                   'needed_first_loadings': [r for r in fam['needed'] if r['v'].endswith(':1')]}
    out['treasury'] = w

    U = json.load(open(os.path.join(HERE, 'uncertain13_out.json')))
    ok = [s for s in U['scan'] if s['M'][1] < s['A'][0]]
    bad = [s for s in U['scan'] if not s['M'][1] < s['A'][0]]
    last = max(ok, key=lambda s: s['rho'])
    first = min(bad, key=lambda s: s['rho']) if bad else None
    assert all(s['rho'] <= last['rho'] for s in ok) and (first is None or first['rho'] > last['rho'])
    r02 = U['rho_0.02']['rows']['12:2']
    out['regions'] = {'scan_step': 0.001, 'rho_sep': U['rho_sep'],
                      'order_certified_up_to': last['rho'], 'M_hi_there': last['M'][1], 'A_lo_there': last['A'][0],
                      'first_not_certified': None if first is None else
                      {'rho': first['rho'], 'M_hi': first['M'][1], 'A_lo': first['A'][0]},
                      'rho_0.02': {'M': r02['M'], 'A': r02['A'], 'certified_window': [r02['M'][1], r02['A'][0]]}}
    return out


def main():
    out = run()
    path = os.path.join(HERE, 'datadriven_out.json')
    text = json.dumps(out, indent=1, sort_keys=True) + '\n'
    if '--check' in sys.argv[1:]:
        assert open(path).read() == text, 'datadriven_out.json differs'
        print('datadriven_out.json reproduced')
        return
    open(path, 'w').write(text)
    c2 = out['crossing']['cap2']
    print('crossing cap 2: B', c2['family']['B'], 'window', c2['window'], 'ranks', c2['ranks'])
    print('  needed:', c2['family']['needed'], 'next turn above B', c2['next_turn_above_B'], c2['admissible'])
    for cap in (1, 3):
        c = out['crossing']['cap%d' % cap]
        print('crossing cap', cap, ': B', c['family']['B'], 'window', c['window'], 'needed', c['family']['needed'])
    r = out['reflected']
    print('reflected: B', r['family']['B'], 'direct', r['family']['direct'], 'window', r['window'], r['family']['rows_11_12'])
    for k, v in out['five'].items():
        print(k, {n: (v[n]['B'], v[n]['M_2:1'], v[n]['A_2:1'], v[n]['direct'], v[n]['window']) for n in ('out_and_back', 'wobble')},
              v['summaries_equal'])
    t = out['treasury']
    print('treasury: B', t['family']['B'], 'direct', t['family']['direct'], 'window', t['window'], 'ranks', t['ranks'])
    print('  dates:', [(d['date'], d['lo'], d['hi']) for d in t['dates']])
    print('  needed first loadings:', t['family']['needed_first_loadings'])
    print('regions:', out['regions'])
    print('gaps:', out['crossing']['followed_log_gaps'], 'turn 9-11', out['crossing']['turn_9_11'], out['base_rates'])
    print('ranks cap1', out['crossing']['cap1']['ranks'], 'cap3', out['crossing']['cap3']['ranks'])


if __name__ == '__main__':
    main()
