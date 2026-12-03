"""crossing13.py -- the constructed thirteen-date crossing of Sections 1, 2 and 4, and its controlled change.

Specification (Supplement S5, Table S4). Three variables. At visit i = 1, ..., 13
    Sigma_i = R(alpha_i) diag(a_i, 9.2 - a_i, 0.8) R(alpha_i)',
R(alpha) the rotation by alpha degrees in the plane of the first two coordinates (the third is fixed), with
    alpha = 0, 1, 2, ..., 10 (visits 1-11), 22, 36 (visits 12, 13);
    a     = 7.2, 7.0, 6.7, 6.3, 5.8, 5.3, 4.9, 4.3, 3.8, 3.3, 2.8, 2.4, 2.0.
The followed line is R(alpha_i) e_1, with eigenvalue a_i: rank 1 at visits 1-7, rank 2 at visits 8-13.
Design: visit cap L = 2, turn limit eps = 20 degrees, founder 1:1, target 13:2.
The controlled change rotates visit 11 by phi degrees (alpha_11 = 10 + phi), all eigenvalues kept.

Writes replay/crossing13_out.json (every number quoted in the text) and data/crossing13_matrices.tex
(Table S4). With --eigentrail it repeats the reach computation with EigenTrail 0.3.0 in point mode.
Run: python3 replay/crossing13.py [--eigentrail]   (from the archive's top folder; NumPy; EigenTrail needs Python 3.14)
"""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import trailcore as tc  # noqa: E402

T, P, L, EPS = 13, 3, 2, 20.0
ALPHA = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 22, 36]
A1 = [7.2, 7.0, 6.7, 6.3, 5.8, 5.3, 4.9, 4.3, 3.8, 3.3, 2.8, 2.4, 2.0]
TOTAL, THIRD = 10.0, 0.8
F, Y = (1, 1), (13, 2)


def rot(deg):
    t = math.radians(deg)
    return np.array([[math.cos(t), -math.sin(t), 0.0], [math.sin(t), math.cos(t), 0.0], [0.0, 0.0, 1.0]])


def build(phi=0.0):
    al = list(ALPHA)
    al[10] = al[10] + phi
    S = []
    for i in range(T):
        Q = rot(al[i])
        M = Q @ np.diag([A1[i], TOTAL - THIRD - A1[i], THIRD]) @ Q.T
        S.append((M + M.T) / 2)                       # exactly symmetric in floating point
    return np.array(S), al


def analyse(phi=0.0):
    S, al = build(phi)
    lines, vals = tc.lines_of(S)
    th = tc.thresholds(lines, T, L, F, Y, EPS)
    perms = tc.matching(lines, T, P)
    chain = tc.follow(perms, 1)
    return S, al, lines, vals, th, perms, chain


def r(x, d=6):
    return None if x == math.inf else round(float(x), d)


S, al, lines, vals, th, perms, chain = analyse(0.0)
followed = [(i, 1 if i <= 7 else 2) for i in range(1, T + 1)]
# the followed line is R(alpha_i) e_1: check that the labels above carry it
for i, k in followed:
    assert abs(abs(float(lines[(i, k)] @ rot(al[i - 1])[:, 0])) - 1.0) < 1e-12
out = {'spec': {'alpha': ALPHA, 'a': A1, 'total': TOTAL, 'third': THIRD, 'L': L, 'eps': EPS,
                'founder': list(F), 'target': list(Y)}}
out['shares'] = {'%d:%d' % v: r(vals[v] / TOTAL * 100, 4) for v in sorted(vals)}
out['followed'] = ['%d:%d' % v for v in followed]
out['followed_share'] = [r(A1[i] / TOTAL * 100, 4) for i in range(T)]
out['pc1_share'] = [r(vals[(i, 1)] / TOTAL * 100, 4) for i in range(1, T + 1)]
out['step_7_8'] = {'to_8:1': r(tc.turn(lines[(7, 1)], lines[(8, 1)])),
                   'to_8:2': r(tc.turn(lines[(7, 1)], lines[(8, 2)]))}
out['turns_followed'] = [r(tc.turn(lines[followed[j]], lines[followed[j + 1]])) for j in range(T - 1)]
out['shortcut_11_13'] = r(tc.turn(lines[(11, 2)], lines[(13, 2)]))
out['endpoint'] = {'1:1_13:1': r(tc.turn(lines[F], lines[(13, 1)])), '1:1_13:2': r(tc.turn(lines[F], lines[Y]))}
out['B_fy'] = r(th['B_fy'])
out['route'] = ['%d:%d' % v for v in tc.route(lines, T, L, F, Y)]
out['thresholds'] = [{k: (r(v) if isinstance(v, float) else v) for k, v in row.items()} for row in th['rows']]
out['matching_perms'] = [list(p) for p in perms]
out['matching_chain'] = chain
out['rank1_chain_turn_7_8'] = out['step_7_8']['to_8:1']
cls = {(row['date'], row['rank']): row for row in th['rows']}
out['followed_classes'] = [{'label': '%d:%d' % z, 'M': r(cls[z]['M']), 'A': r(cls[z]['A']), 'class': cls[z]['class']}
                           for z in followed[1:-1]]
# every admissible edge (for the graph figure): turn <= eps
out['admissible_edges'] = [['%d:%d' % a, '%d:%d' % b, r(w, 4)] for (a, b), w in sorted(th['edges'].items()) if w <= EPS]
out['eligible_edge_count'] = len(th['edges'])

# ---------------------------------------------------------------- the controlled change at visit 11
PHI = 8.0
S8, al8, lines8, vals8, th8, perms8, chain8 = analyse(PHI)
cls8 = {(row['date'], row['rank']): row for row in th8['rows']}
out['rotation'] = {
    'phi': PHI,
    'same_matching': perms8 == perms,
    'same_eigenvalues': bool(np.allclose(np.linalg.eigvalsh(S8[10]), np.linalg.eigvalsh(S[10]))),
    'B_fy': r(th8['B_fy']),
    'turn_10_11': r(tc.turn(lines8[(10, 2)], lines8[(11, 2)])),
    'turn_11_12': r(tc.turn(lines8[(11, 2)], lines8[(12, 2)])),
    'turn_11_13': r(tc.turn(lines8[(11, 2)], lines8[(13, 2)])),
    'route': ['%d:%d' % v for v in tc.route(lines8, T, L, F, Y)],
    'followed_classes': [{'label': '%d:%d' % z, 'M': r(cls8[z]['M']), 'A': r(cls8[z]['A']), 'class': cls8[z]['class']}
                         for z in followed[1:-1]],
}
# scan of phi: matching identical to phi = 0, and the class of 12:2
scan = []
for k in range(-200, 201):
    phi = k * 0.25
    _, _, _, _, thp, pp, _ = analyse(phi)
    row = {(q['date'], q['rank']): q for q in thp['rows']}[(12, 2)]
    scan.append({'phi': phi, 'same_matching': pp == perms, 'M': r(row['M'], 4), 'A': r(row['A'], 4),
                 'class': row['class']})
same = [s['phi'] for s in scan if s['same_matching']]
opt = [s['phi'] for s in scan if s['class'] == 'optional']
out['rotation_scan'] = {'grid_step': 0.25, 'matching_identical_min': min(same), 'matching_identical_max': max(same),
                        'optional_min': min(opt), 'optional_max': max(opt),
                        'contiguous_same': all(s['same_matching'] for s in scan if min(same) <= s['phi'] <= max(same)),
                        'contiguous_optional': all(s['class'] == 'optional' for s in scan
                                                   if min(opt) <= s['phi'] <= max(opt))}
# analytic form (Supplement S5): matching is unchanged while both in-plane turns at visit 11 stay below 45
# degrees, |1 + phi| < 45 and |12 - phi| < 45; the bypass threshold of 12:2 is max(1 + phi, 26 - phi) for
# phi >= -1, so 12:2 is optional exactly when 6 <= phi <= 19 (equality included).
for s_ in scan:
    phi = s_['phi']
    if -1 <= phi <= 44:
        assert abs(s_['A'] - max(1 + phi, 26 - phi)) < 1e-3, s_
    assert s_['same_matching'] == (abs(1 + phi) < 45 and abs(12 - phi) < 45) or abs(abs(12 - phi) - 45) < 1e-9 \
        or abs(abs(1 + phi) - 45) < 1e-9, s_
    if abs(phi - 6) > 1e-9 and abs(phi - 19) > 1e-9:
        assert (s_['class'] == 'optional') == (6 <= phi <= 19), s_
out['rotation_window_analytic'] = {'matching_open_interval': [-33, 44], 'optional_closed_interval': [6, 19],
                                   'A_12_2': 'max(1 + phi, 26 - phi) for -1 <= phi <= 44'}
out['rotation_scan_rows'] = scan

here = os.path.dirname(os.path.abspath(__file__))
CHECK = '--check' in sys.argv          # write nothing; require the files on disk to equal what is computed
if not CHECK:
    with open(os.path.join(here, 'crossing13_out.json'), 'w') as fh:
        json.dump(out, fh, indent=1)

# ---------------------------------------------------------------- Table S4: the thirteen matrices
tex = ['% generated by replay/crossing13.py -- do not edit. Entries of Sigma_i to four decimals.']
for i in range(T):
    M = S[i]
    tex.append('%d & %d & %.1f & %.1f & %.4f & %.4f & %.4f & %.4f\\\\' % (
        i + 1, ALPHA[i], A1[i], TOTAL - THIRD - A1[i], M[0, 0], M[0, 1], M[1, 1], M[2, 2]))
if CHECK:
    assert open(os.path.join(here, '..', 'data', 'crossing13_matrices.tex')).read() == '\n'.join(tex) + '\n', \
        'data/crossing13_matrices.tex differs'
    print('check: crossing13_matrices.tex reproduced')
else:
    with open(os.path.join(here, '..', 'data', 'crossing13_matrices.tex'), 'w') as fh:
        fh.write('\n'.join(tex) + '\n')

print('B(f,13:2) =', out['B_fy'], ' route', ' '.join(out['route']))
print('turns along followed:', out['turns_followed'])
print('step 7->8:', out['step_7_8'], ' shortcut 11->13:', out['shortcut_11_13'], ' endpoint:', out['endpoint'])
print('PC1 shares 1, 13:', out['pc1_share'][0], out['pc1_share'][-1], ' followed share 13:', out['followed_share'][-1])
print('matching chain from 1:1:', chain)
for c in out['followed_classes']:
    print('  %-5s M = %6.2f  A = %6.2f  %s' % (c['label'], c['M'], c['A'], c['class']))
print('rotation phi=8:', {k: v for k, v in out['rotation'].items() if k != 'followed_classes'})
for c in out['rotation']['followed_classes'][-3:]:
    print('  %-5s M = %6.2f  A = %6.2f  %s' % (c['label'], c['M'], c['A'], c['class']))
print('scan:', out['rotation_scan'])

if '--eigentrail' in sys.argv:
    import eigentrail as et
    res = {}
    for name, SS in (('original', S), ('rotated', S8)):
        rep = et.track_rolling(SS, list(range(1, T + 1)), tolerance=EPS, mode='point', lag_cap=L,
                               founders=[{'date': 0, 'lens': 'covariance', 'ranks': [1]}],
                               features=['x1', 'x2', 'x3'], units=['unit'] * 3, frame='identity',
                               lenses=('covariance',))
        assert et.check_rolling_lineage_json(rep.request_json, rep.report_json) is True
        parts = {p['date']: p for p in rep.records('partitions')}
        for rec in rep.records('founders'):
            if rec['kind'] != 'target':
                continue
            n = rec['node']
            date = max(d for d, p in parts.items() if p['first_node'] <= n)
            rank = n - parts[date]['first_node'] + 1
            if date == T - 1 and rank == 2:
                fam = {f['family']: (f['reach']['kind'], f['upper'].get('degrees')) for f in rec['families']}
                res[name] = fam['line_only']
                print('EigenTrail 0.3.0 point mode, %s: 13:2 reach %s, bottleneck %s' % (name, fam['line_only'][0],
                                                                                         fam['line_only'][1]))
    out['eigentrail_0_3_0'] = {k: [v[0], v[1]] for k, v in res.items()}
    if not CHECK:
        with open(os.path.join(here, 'crossing13_out.json'), 'w') as fh:
            json.dump(out, fh, indent=1)

if CHECK:
    disk = json.load(open(os.path.join(here, 'crossing13_out.json')))
    if '--eigentrail' not in sys.argv:          # without the release, compare everything but its record
        disk.pop('eigentrail_0_3_0', None)
    assert json.dumps(disk, indent=1) == json.dumps(out, indent=1), 'crossing13_out.json differs'
    print('check: crossing13_out.json reproduced' + ('' if '--eigentrail' in sys.argv else ' (without the EigenTrail record)'))
