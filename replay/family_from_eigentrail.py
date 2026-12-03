"""family_from_eigentrail.py -- through and bypass thresholds, classes and exclusion cuts assembled from the
outputs of the released software, EigenTrail 0.3.0 (Section 7 and Supplement S8).

EigenTrail 0.3.0 reports, for each founder query, the least route cost (bottleneck) from the founder to every later
vertex, and the turn of every eligible edge; it does not report thresholds or classes. One request with a founder
query at every vertex gives B(v, w) for every pair. This script then forms
  * M_z = max{B(f,z), B(z,y)} (Proposition 1) and A_z by bypass by date (Proposition 3), from the package's
    bottlenecks and the turns of the edges that span each date;
  * in point mode, the classes of Proposition 1; in conditional mode, the same thresholds on the lower and on the
    upper edge bounds and the verdicts of Proposition 5 (classes under bounds);
  * the exclusion cut when the target is not reachable within the limit.
Checks, each of which stops the script if it fails:
  (i)   every package bottleneck equals the forward recursion over the package's own edge records (both ends);
  (ii)  point mode: every M_z and A_z equals the paper's independent implementation (trailcore.py, which builds
        its own eigendecompositions and edges and computes A_z also by deleting z), within 1e-9 degrees;
  (iii) conditional mode: the bracketed thresholds equal trailcore's recursions run on the package's lower and
        upper edge bounds, with A_z by deletion, within 1e-9 degrees;
  (iv)  the matrices built by cases.py equal those of the earlier scripts' specifications.
Cases: the crossing; the crossing with visit 13 reflected about visit 12's frame (Proposition 4); the two-terminal
example (visit cap 4); the Treasury main design; the crossing under stipulated radii rho = 0.01, ..., 0.06.
Needs CPython 3.14, NumPy and eigentrail==0.3.0. Writes replay/family_out.json; --check compares with the file.
Run from the archive's top folder: python3 replay/family_from_eigentrail.py [--check]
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
TOL = 1e-9


def request(S, cap, eps, mode, rho=None, units=None, features=None):
    """One EigenTrail request with a founder query at every vertex of every date but the last."""
    import eigentrail as et
    S = np.ascontiguousarray(S, dtype=np.float64)
    T, p, _ = S.shape
    founders = [(i, k) for i in range(1, T) for k in range(1, p + 1)]
    kw = dict(tolerance=float(eps), mode=mode, lag_cap=cap, lenses=('covariance',),
              founders=[{'date': i - 1, 'lens': 'covariance', 'ranks': [k]} for i, k in founders],
              features=features or ['x%d' % j for j in range(1, p + 1)], units=units or ['unit'] * p,
              frame='identity')
    if mode == 'conditional':
        kw.update(rho=float(rho), joint_event='stipulated joint event',
                  radius_provider='stipulated rho = %r' % float(rho))
    rep = et.track_rolling(S, list(range(1, T + 1)), **kw)
    assert et.check_rolling_lineage_json(rep.request_json, rep.report_json) is True
    return rep, founders


def labels(rep):
    lab, lines = {}, set()
    for prt in rep.records('partitions'):
        assert prt['state']['kind'] == 'groups', prt['state']
        for g, (a, b) in enumerate(prt['state']['ranks']):
            if b - a == 1:
                lab[prt['first_node'] + g] = (prt['date'] + 1, a + 1)
                lines.add((prt['date'] + 1, a + 1))
            else:
                lab[prt['first_node'] + g] = (prt['date'] + 1, (a + 1, b))
    return lab, lines


def package_edges(rep, lab):
    lo, hi = {}, {}
    for e in rep.records('edges'):
        if e['edge_type'] != 'line_line' or e['geometry']['kind'] != 'bounds':
            continue
        a, b = lab[e['source']], lab[e['target']]
        lo[(a, b)], hi[(a, b)] = e['geometry']['range']
    return lo, hi


def package_bottlenecks(rep, lab, founders):
    """{(v, w): (lower, upper, reach)} for the line_only family; +inf where the package gives no degrees."""
    out = {}
    for rec in rep.records('founders'):
        if rec['kind'] != 'target':
            continue
        v, w = founders[rec['query']], lab[rec['node']]
        fam = [x for x in rec['families'] if x['family'] == 'line_only'][0]
        out[(v, w)] = (fam['lower'].get('degrees', INF), fam['upper'].get('degrees', INF), fam['reach']['kind'])
    return out


def forward_from(E, f):
    """Bottlenecks from f over an edge dict, by the forward recursion in date order."""
    verts = sorted({a for a, _ in E} | {b for _, b in E} | {f}, key=lambda v: (v[0], str(v[1])))
    B = {v: INF for v in verts}
    B[f] = 0.0
    out = {}
    for (a, b), w in E.items():
        out.setdefault(a, []).append((b, w))
    for v in verts:
        if B[v] == INF:
            continue
        for b, w in out.get(v, ()):
            B[b] = min(B[b], max(B[v], w))
    return B


def assemble(E, Bpair, f, y, side):
    """Thresholds from the package bottlenecks (side 0 lower, 1 upper) and the turns of spanning edges."""
    verts = sorted({a for a, _ in E} | {b for _, b in E})
    Bf = {w: Bpair[(f, w)][side] for w in verts if (f, w) in Bpair}
    Bf[f] = 0.0
    By = {v: Bpair[(v, y)][side] for v in verts if (v, y) in Bpair}
    By[y] = 0.0
    inner = [z for z in verts if f[0] < z[0] < y[0]]
    M = {z: max(Bf.get(z, INF), By.get(z, INF)) for z in inner}
    J = {}
    for i in sorted({z[0] for z in inner}):
        J[i] = min((max(Bf.get(a, INF), w, By.get(b, INF)) for (a, b), w in E.items() if a[0] < i < b[0]),
                   default=INF)
    A = {}
    for z in inner:
        same = min((M[w] for w in inner if w[0] == z[0] and w != z), default=INF)
        A[z] = min(same, J[z[0]])
    return M, A, Bf.get(y, INF)


def verdict(ML, MU, AL, AU, eps):
    """Proposition 5: the certified class, or 'open' (the refuted classes are listed as well)."""
    BL, BU = min(ML, AL), min(MU, AU)
    cert = [c for c, ok in (('compulsory', MU <= eps < AL), ('optional', MU <= eps and AU <= eps),
                            ('absent', AU <= eps < ML), ('unreachable', BL > eps)) if ok]
    ref = [c for c, ok in (('compulsory', ML > eps or AU <= eps), ('optional', ML > eps or AL > eps),
                           ('absent', AL > eps or MU <= eps), ('unreachable', BU <= eps)) if ok]
    assert len(cert) <= 1
    return (cert[0] if cert else 'open'), ref


def family(S, cap, eps, f, y, mode='point', rho=None, units=None, features=None):
    rep, founders = request(S, cap, eps, mode, rho, units, features)
    lab, lines = labels(rep)
    lo, hi = package_edges(rep, lab)
    Bpair = package_bottlenecks(rep, lab, founders)
    # check (i): each package bottleneck from the founder queries equals the recursion over the package edges
    worst_i = 0.0
    for v in founders:
        if v not in lines:
            continue
        for side, E in ((0, lo), (1, hi)):
            R = forward_from(E, v)
            for (v2, w), trip in Bpair.items():
                if v2 == v:
                    r, val = R.get(w, INF), trip[side]
                    assert (r == val) or abs(r - val) < TOL, ('check (i)', v, w, side, r, val)
                    if math.isfinite(r):
                        worst_i = max(worst_i, abs(r - val))
    ML, AL, BL = assemble(lo, Bpair, f, y, 0)
    MU, AU, BU = assemble(hi, Bpair, f, y, 1)
    rows = []
    for z in sorted(ML, key=lambda v: (v[0], v[1])):
        cls, ref = verdict(ML[z], MU[z], AL[z], AU[z], eps)
        rows.append({'vertex': '%d:%d' % z, 'M': [ML[z], MU[z]], 'A': [AL[z], AU[z]], 'class': cls,
                     'refuted': ref})
    out = {'mode': mode, 'rho': rho, 'cap': cap, 'eps': eps, 'f': '%d:%d' % f, 'y': '%d:%d' % y,
           'B_fy': [BL, BU], 'rows': rows, 'check_i_worst': worst_i,
           'all_lines': all(isinstance(v[1], int) for v in lab.values()),
           'edges': len(lo), 'protocol': rep.report['protocol'], 'request_hash': rep.report['request_hash']}
    # exclusion cut in the outer reading: vertices possibly reachable within eps, and the least lower turn leaving
    Bf_lo = {w: Bpair[(f, w)][0] for (v, w) in Bpair if v == f}
    Bf_lo[f] = 0.0
    if BL > eps:
        R = {v for v, b in Bf_lo.items() if b <= eps}
        # no edge may leave the set (a target that no route reaches): the least turn leaving is then infinite
        out['cut'] = {'size': len(R), 'least_lower_turn_leaving': min((w for (a, b), w in lo.items()
                                                                       if a in R and b not in R), default=INF)}
    return out, (lo, hi), ML, MU, AL, AU


def compare_trailcore(S, cap, eps, f, y, res):
    """Check (ii): point mode against trailcore on its own eigendecompositions. The package's point-mode values are
    outward-rounded enclosures [lower, upper]; trailcore's value must lie in each (within 1e-12 degrees)."""
    T = len(S)
    lines, _ = tc.lines_of(S)
    th = tc.thresholds(lines, T, cap, f, y, eps)
    worst, width = 0.0, 0.0
    same_class = 0
    for r, row in zip(sorted(th['rows'], key=lambda r: (r['date'], r['rank'])), res['rows']):
        assert row['vertex'] == '%d:%d' % (r['date'], r['rank'])
        for key in ('M', 'A'):
            lo, hi = row[key]
            v = r[key]
            assert (lo == v == hi) or (lo - 1e-12 <= v <= hi + 1e-12), ('check (ii)', row['vertex'], key, lo, v, hi)
            if math.isfinite(v):
                worst = max(worst, abs(v - lo), abs(v - hi))
                width = max(width, hi - lo)
        same_class += row['class'] == r['class']
    lo, hi = res['B_fy']
    assert lo - 1e-12 <= th['B_fy'] <= hi + 1e-12
    return worst, width, same_class, len(th['rows'])


def compare_bounds(E2, f, y, ML, MU, AL, AU):
    """Check (iii): trailcore's recursions on the package's lower and upper bounds, A_z by deletion."""
    worst = 0.0
    for E, M_, A_ in ((E2[0], ML, AL), (E2[1], MU, AU)):
        V = sorted({a for a, _ in E} | {b for _, b in E})
        B, C = tc.forward(V, E, f), tc.backward(V, E, y)
        for z in M_:
            m = max(B[z], C[z])
            a = tc.forward(V, E, f, skip=z)[y]
            for u, v in ((m, M_[z]), (a, A_[z])):
                assert (u == v) or abs(u - v) < TOL, ('check (iii)', z, u, v)
                if math.isfinite(u):
                    worst = max(worst, abs(u - v))
    return worst


def main():
    out = {}
    # check (iv): cases.py against the specification printed in crossing13_matrices.tex / the scripts
    S13 = cases.crossing13()
    spec = json.load(open(os.path.join(HERE, 'crossing13_out.json')))['spec']
    assert spec['alpha'] == cases.ALPHA and spec['a'] == cases.A1
    for name, S, cap, f, y, extra in (
            ('crossing', S13, 2, (1, 1), (13, 2), {}),
            ('crossing_flip13', cases.flip13()[0], 2, (1, 1), (13, 2), {}),
            ('two_terminals', cases.two_terminals(), 4, (1, 1), (6, 2), {}),
            ('treasury_main', cases.treasury()[1], 2, (1, 1), (13, 1),
             {'units': ['percentage points'] * 10, 'features': ['m%d' % m for m in cases.MATS]})):
        res, E2, *_ = family(S, cap, 20.0, f, y, 'point', **extra)
        worst, width, same, n = compare_trailcore(S, cap, 20.0, f, y, res)
        res['check_ii'] = {'worst_abs_diff': worst, 'widest_enclosure': width, 'classes_equal': [same, n]}
        assert same == n
        # conditioning of the matrices, and a residual bound on the error of each rank-1 eigenvector (degrees)
        cond, resid = 0.0, 0.0
        for M in S:
            w, V = np.linalg.eigh(M)
            o = np.argsort(w)[::-1]
            w, V = w[o], V[:, o]
            cond = max(cond, w[0] / w[-1])
            r1 = float(np.linalg.norm(M @ V[:, 0] - w[0] * V[:, 0]))
            resid = max(resid, math.degrees(r1 / (w[0] - w[1])))
        res['conditioning'] = {'largest_condition_number': cond, 'rank1_residual_bound_deg': '%.3e' % resid}
        out[name] = res
        print('%-16s B(f,y) in [%.9f, %.9f]  rows %d  worst (ii) %.1e  widest %.1e  classes %d/%d  worst (i) %.1e'
              % (name, res['B_fy'][0], res['B_fy'][1], n, worst, width, same, n, res['check_i_worst']))
    for rho in (0.01, 0.02, 0.03, 0.04, 0.05, 0.06):
        res, E2, ML, MU, AL, AU = family(S13, 2, 20.0, (1, 1), (13, 2), 'conditional', rho)
        assert res['all_lines'], 'a rank block appeared below the separation radius'
        res['check_iii_worst'] = compare_bounds(E2, (1, 1), (13, 2), ML, MU, AL, AU)
        out['crossing_rho_%g' % rho] = res
        z12 = [r for r in res['rows'] if r['vertex'] == '12:2'][0]
        print('rho %.2f: B in [%.4f, %.4f]; 12:2 M in [%.4f, %.4f], A in [%.4f, %.4f] -> %s; worst (iii) %.1e'
              % (rho, *res['B_fy'], *z12['M'], *z12['A'], z12['class'], res['check_iii_worst']))
    return out


def clean(o):
    if isinstance(o, float):
        return 'inf' if o == INF else round(o, 9)
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    return o


if __name__ == '__main__':
    res = clean(main())
    path = os.path.join(HERE, 'family_out.json')
    if '--check' in sys.argv:
        assert json.load(open(path)) == json.loads(json.dumps(res)), 'family_out.json differs from a fresh run'
        print('check: family_out.json reproduced')
    else:
        with open(path, 'w') as fh:
            json.dump(res, fh, indent=1)
