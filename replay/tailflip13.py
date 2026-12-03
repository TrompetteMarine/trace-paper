"""tailflip13.py -- Proposition 4 on the constructed crossing (Section 4.2, Supplement S5).

The flipped sequence keeps visits 1 to 12 and replaces visit 13 by D Sigma_13 D, where D is the reflection that
fixes visit 12's eigenframe and reverses its first axis R(22)e2 (cases.flip13). Computed here, with trailcore:
  * the eigenvalues and every turn between two dates that are not on opposite sides of visit 12 (all ranks),
    which Proposition 4 says are unchanged, and the turns of the edges that span visit 12, which may change;
  * adjacent overlap matching on both sequences;
  * at visit cap 2 and 20 degrees: B(f,y), the direct turn, and the thresholds and class of every followed
    loading; at visit cap 1, every threshold of both sequences (they must be equal).
Plain Python 3 and NumPy. Writes replay/tailflip13_out.json; --check compares with the file.
Run from the archive's top folder: python3 replay/tailflip13.py [--check]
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

T, P, EPS = 13, 3, 20.0
F, Y = (1, 1), (13, 2)


def plane_angle(u):
    """Direction in degrees, in [0, 180), of a line lying in the plane of the first two coordinates."""
    assert abs(u[2]) < 1e-12
    return math.degrees(math.atan2(u[1], u[0])) % 180.0


def run():
    S = cases.crossing13()
    S2, D = cases.flip13()
    out = {}
    l1, v1 = tc.lines_of(S)
    l2, v2 = tc.lines_of(S2)
    out['max_eigenvalue_change'] = max(abs(v1[k] - v2[k]) for k in v1)
    kept, spanning = 0.0, []
    for i in range(1, T + 1):
        for j in range(i + 1, T + 1):
            for a in range(1, P + 1):
                for b in range(1, P + 1):
                    c1 = abs(float(l1[(i, a)] @ l1[(j, b)]))
                    c2 = abs(float(l2[(i, a)] @ l2[(j, b)]))
                    if i < 12 < j:
                        if j - i <= 2:
                            spanning.append({'edge': '%d:%d-%d:%d' % (i, a, j, b),
                                             'before': tc.turn(l1[(i, a)], l1[(j, b)]),
                                             'after': tc.turn(l2[(i, a)], l2[(j, b)])})
                    else:
                        kept = max(kept, abs(c1 - c2))
    out['max_abs_overlap_change_not_spanning_12'] = kept
    out['spanning_edges_cap2'] = spanning
    m1, m2 = tc.matching(l1, T, P), tc.matching(l2, T, P)
    out['matching_identical'] = m1 == m2
    out['followed_line_13_deg'] = [plane_angle(l1[Y]), plane_angle(l2[Y])]
    out['followed_line_12_deg'] = [plane_angle(l1[(12, 2)]), plane_angle(l2[(12, 2)])]
    out['direct'] = [tc.turn(l1[F], l1[Y]), tc.turn(l2[F], l2[Y])]
    res = {}
    for name, lines in (('original', l1), ('flipped', l2)):
        th = tc.thresholds(lines, T, 2, F, Y, EPS)
        res[name] = {'B_fy': th['B_fy'],
                     'rows': {'%d:%d' % (r['date'], r['rank']): [r['M'], r['A'], r['class']] for r in th['rows']},
                     'route': ['%d:%d' % v for v in tc.route(lines, T, 2, F, Y)]}
    out['cap2'] = res
    changed = sorted(k for k in res['original']['rows'] if res['original']['rows'][k] != res['flipped']['rows'][k])
    out['cap2_rows_changed'] = changed
    cap1 = [tc.thresholds(lines, T, 1, F, Y, EPS) for lines in (l1, l2)]
    same1 = all(abs(a['M'] - b['M']) < 1e-12 and abs(a['A'] - b['A']) < 1e-12 if math.isfinite(a['M'])
                else a['M'] == b['M'] for a, b in zip(cap1[0]['rows'], cap1[1]['rows']))
    out['cap1'] = {'B_fy': [cap1[0]['B_fy'], cap1[1]['B_fy']], 'all_thresholds_identical': same1}
    # Proposition 4 says these hold; stop if they do not
    assert out['max_eigenvalue_change'] < 1e-12 and kept < 1e-12 and out['matching_identical'] and same1
    return out


def clean(o):
    if isinstance(o, float):
        return 'inf' if o == math.inf else round(o, 9)
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    return o


if __name__ == '__main__':
    res = clean(run())
    path = os.path.join(HERE, 'tailflip13_out.json')
    if '--check' in sys.argv:
        assert json.load(open(path)) == json.loads(json.dumps(res)), 'tailflip13_out.json differs'
        print('check: tailflip13_out.json reproduced')
    else:
        with open(path, 'w') as fh:
            json.dump(res, fh, indent=1)
        print(json.dumps({k: v for k, v in res.items() if k != 'cap2'}, indent=1))
        for name in ('original', 'flipped'):
            r = res['cap2'][name]
            print(name, 'B =', r['B_fy'], 'route', r['route'])
            print('   12:2', r['rows']['12:2'], ' 11:2', r['rows']['11:2'])
