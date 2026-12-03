"""uncertain13.py -- the constructed crossing under stipulated regions (Section 6.2 and Supplement S7).

Each matrix Sigma_i is replaced by its Thompson region of radius rho, the set of positive definite S with
max |log eig(Sigma_i^{-1/2} S Sigma_i^{-1/2})| <= rho, and the radius is stipulated: no sampling model and no
coverage are claimed. Below rho_sep, half the smallest log-gap between consecutive eigenvalues over all visits,
every rank stays separated in every region, so every sequence in the regions has the same vertices and
Proposition 5 applies. EigenTrail 0.3.0 gives the bounds on every edge (its group bound) and the bottlenecks;
family_from_eigentrail.py assembles the bracketed thresholds and the verdicts. This script
  * scans rho over (0, rho_sep) in steps of 0.001 and records, for visit 12's second loading, the bounds on M and A and the verdict
    at 20 degrees, and the verdict of every followed loading;
  * finds by bisection the radii at which the upper bound on M and the lower bound on A reach 20 degrees;
  * records the bounds of every followed loading at rho = 0.02, for the class chart at every turn limit;
  * samples sequences inside the regions (half of them with an eigenvalue factor on the boundary e^{+-rho}) at
    rho = 0.02 and 0.05, computes their exact classes at 20 degrees with trailcore, and counts contradictions
    with a certified or refuted verdict (there must be none);
  * records the verdicts at rho = 0.05: how many interior loadings have a certified class, and how many a refuted one.
Needs CPython 3.14, NumPy and eigentrail==0.3.0. Writes replay/uncertain13_out.json; --check compares with it.
Run from the archive's top folder: python3 replay/uncertain13.py [--check]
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
import family_from_eigentrail as ff  # noqa: E402

EPS, CAP = 20.0, 2
F, Y = (1, 1), (13, 2)
FOLLOWED = ['%d:1' % i for i in range(2, 8)] + ['%d:2' % i for i in range(8, 13)]
SEED = 20261134


def rho_sep(S):
    gaps = []
    for M in S:
        w = np.sort(np.linalg.eigvalsh(M))[::-1]
        gaps += [math.log(w[k] / w[k + 1]) for k in range(len(w) - 1)]
    return min(gaps) / 2


def at(S, rho):
    res = ff.family(S, CAP, EPS, F, Y, 'conditional', rho)[0]
    assert res['all_lines']
    return res


def row(res, v):
    return [r for r in res['rows'] if r['vertex'] == v][0]


def bisect(S, lo, hi, test, tol=1e-6):
    """test(rho) is True at lo and False at hi; returns the crossing radius to within tol."""
    assert test(lo) and not test(hi)
    while hi - lo > tol:
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if test(mid) else (lo, mid)
    return (lo + hi) / 2


def sample(S, rho, n, rng):
    """n sequences inside the regions: Sigma^{1/2} expm(H) Sigma^{1/2}, H = O diag(h) O', |h| <= rho."""
    out = []
    roots = []
    for M in S:
        w, V = np.linalg.eigh(M)
        roots.append(V @ np.diag(np.sqrt(w)) @ V.T)
    for it in range(n):
        seq = []
        for R in roots:
            q, r = np.linalg.qr(rng.standard_normal((3, 3)))
            O = q * np.sign(np.diag(r))
            h = rng.uniform(-rho, rho, 3)
            if it % 2:
                h[int(rng.integers(0, 3))] = rho * rng.choice([-1.0, 1.0])
            E = O @ np.diag(np.exp(h)) @ O.T
            X = R @ E @ R
            seq.append((X + X.T) / 2)
        out.append(np.array(seq))
    return out


def run():
    S = cases.crossing13()
    rs = rho_sep(S)
    out = {'rho_sep': rs, 'eps': EPS}
    grid = [round(0.001 * k, 4) for k in range(1, 66)]
    assert grid[-1] < rs
    scan = []
    for rho in grid:
        res = at(S, rho)
        z = row(res, '12:2')
        scan.append({'rho': rho, 'B': res['B_fy'], 'M': z['M'], 'A': z['A'], 'class': z['class'],
                     'followed': {v: row(res, v)['class'] for v in FOLLOWED}})
    out['scan'] = scan
    cls = [s['class'] for s in scan]
    k = cls.index('open') if 'open' in cls else len(cls)
    assert all(c == 'compulsory' for c in cls[:k]) and all(c == 'open' for c in cls[k:]), cls
    out['rho_M'] = bisect(S, 0.02, 0.03, lambda r: row(at(S, r), '12:2')['M'][1] <= EPS)
    out['rho_A'] = bisect(S, 0.04, 0.05, lambda r: row(at(S, r), '12:2')['A'][0] > EPS)
    out['rho_c'] = min(out['rho_M'], out['rho_A'])
    res02 = at(S, 0.02)
    out['rho_0.02'] = {'B': res02['B_fy'], 'rows': {v: {'M': row(res02, v)['M'], 'A': row(res02, v)['A'],
                                                          'class': row(res02, v)['class']} for v in FOLLOWED}}
    rng = np.random.default_rng(SEED)
    soundness = {}
    for rho in (0.02, 0.05):
        res = at(S, rho)
        verdict = {r['vertex']: (r['class'], r['refuted']) for r in res['rows']}
        bad, certified_checks, n = 0, 0, 200
        for seq in sample(S, rho, n, rng):
            lines, _ = tc.lines_of(seq)
            th = tc.thresholds(lines, 13, CAP, F, Y, EPS)
            for r in th['rows']:
                v = '%d:%d' % (r['date'], r['rank'])
                c, refuted = verdict[v]
                if c != 'open':
                    certified_checks += 1
                    bad += r['class'] != c
                bad += r['class'] in refuted
        soundness['%g' % rho] = {'sequences': n, 'certified_checks': certified_checks, 'contradictions': bad}
        assert bad == 0
    out['sampling'] = soundness
    # the verdicts at rho = 0.05 (no random draws, so the sampling above is unchanged): no interior loading has a
    # certified class, but the bounds still refute classes; e.g. visit 2's third loading cannot be compulsory or
    # optional at 20 deg, since the lower bound on its through-threshold is far above the limit
    res05 = at(S, 0.05)
    rows05 = res05['rows']
    out['rho_0.05'] = {'rows': len(rows05),
                       'certified': sum(1 for r in rows05 if r['class'] != 'open'),
                       'with_refuted': sum(1 for r in rows05 if r['refuted']),
                       'refuted_compulsory_and_optional': sum(1 for r in rows05
                                                              if {'compulsory', 'optional'} <= set(r['refuted'])),
                       'M_2:3': row(res05, '2:3')['M']}
    return out


if __name__ == '__main__':
    res = ff.clean(run())
    path = os.path.join(HERE, 'uncertain13_out.json')
    if '--check' in sys.argv:
        assert json.load(open(path)) == json.loads(json.dumps(res)), 'uncertain13_out.json differs'
        print('check: uncertain13_out.json reproduced')
    else:
        with open(path, 'w') as fh:
            json.dump(res, fh, indent=1)
        print('rho_sep %.6f  rho_M %.6f  rho_A %.6f  rho_c %.6f' % (res['rho_sep'], res['rho_M'], res['rho_A'],
                                                                   res['rho_c']))
        for s in res['scan']:
            print('rho %.4f  M [%.3f, %.3f]  A [%.3f, %.3f]  %s  %s' % (s['rho'], *s['M'], *s['A'], s['class'],
                  ' '.join('%s=%s' % (v, c[:4]) for v, c in s['followed'].items())))
        print(res['sampling'])
