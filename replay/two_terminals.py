"""Supplement example: one founder reaching two different terminal lines (exact matrices, no uncertainty).
Six dates, 2 x 2 covariances with eigenvalues 4 and 1; the rank-1 line at date i is at 18(i-1) degrees.
Founder: date 1, rank 1. Turn limit 20 degrees; visit caps 3, 4 and 5. Computes, by the forward and backward
minimum-of-maxima recursions of Section 3, the least route cost B to every vertex, and for the target
(6:2) the through- and bypass thresholds of every interior label. Run with plain Python 3 and NumPy.
With --eigentrail it repeats the reach computation with EigenTrail 0.3.0 in point mode (Python 3.14).
Writes replay/two_terminals_out.json and data/two_terminals_table.tex (Table S3); with --check it writes nothing and
requires both files to equal what it computes."""
import itertools, json, math, os, sys
import numpy as np

T, EPS = 6, 20.0
def cov(i):
    a = math.radians(18 * (i - 1)); R = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
    return R @ np.diag([4.0, 1.0]) @ R.T
S = np.array([(cov(i) + cov(i).T) / 2 for i in range(1, T + 1)])
lines = {}
for i in range(1, T + 1):
    w, V = np.linalg.eigh(S[i - 1]); order = np.argsort(w)[::-1]
    for k, j in enumerate(order, start=1):
        lines[(i, k)] = V[:, j]
def turn(u, v):
    return math.degrees(math.acos(min(1.0, abs(float(u @ v)))))
def solve(cap):
    V = sorted(lines); E = {(a, b): turn(lines[a], lines[b]) for a in V for b in V if 1 <= b[0] - a[0] <= cap}
    f = (1, 1); B = {v: math.inf for v in V}; B[f] = 0.0
    for v in V:
        for (a, b), w in E.items():
            if a == v and B[a] < math.inf: B[b] = min(B[b], max(B[a], w))
    return V, E, B
def back(V, E, y):
    C = {v: math.inf for v in V}; C[y] = 0.0
    for v in reversed(V):
        for (a, b), w in E.items():
            if b == v and C[b] < math.inf: C[a] = min(C[a], max(C[b], w))
    return C
out = {}
for cap in (3, 4, 5):
    V, E, B = solve(cap)
    out[cap] = {'B_6_1': B[(6, 1)], 'B_6_2': B[(6, 2)]}
    print('visit cap %d: B(f, 6:1) = %.6f, B(f, 6:2) = %.6f' % (cap, B[(6, 1)], B[(6, 2)]))
V, E, B = solve(4); y = (6, 2); C = back(V, E, y)
print('target 6:2, visit cap 4, eps = 20:')
rows = []
for z in V:
    if not 1 < z[0] < 6: continue
    M = max(B[z], C[z])
    same = min((max(B[w], C[w]) for w in V if w[0] == z[0] and w != z), default=math.inf)
    span = min((max(B[a], wt, C[b]) for (a, b), wt in E.items() if a[0] < z[0] < b[0]), default=math.inf)
    A = min(same, span)
    cls = ('compulsory' if M <= EPS < A else 'optional' if M <= EPS and A <= EPS else
           'absent' if A <= EPS < M else 'unreachable')
    rows.append((z, M, A, cls)); print('  %d:%d  M = %7.3f  A = %7.3f  %s' % (z[0], z[1], M, A, cls))
out['thresholds_6_2_cap4'] = [[z[0], z[1], M, A, c] for z, M, A, c in rows]
HERE = os.path.dirname(os.path.abspath(__file__))
table = ['% Generated from replay/two_terminals_out.json (replay/two_terminals.py); do not edit.']
for z, M, A, c in rows:
    table.append('$\\vtx{%d}{%d}$ & $%.0f^\\circ$ & $%.0f^\\circ$ & %s\\\\' % (z[0], z[1], M, A, c))
files = {os.path.join(HERE, 'two_terminals_out.json'): json.dumps(out, indent=1),
         os.path.join(HERE, '..', 'data', 'two_terminals_table.tex'): '\n'.join(table) + '\n'}
for path, text in files.items():
    if '--check' in sys.argv:
        assert open(path).read() == text, path + ' differs'
        print('check: %s reproduced' % os.path.basename(path))
    else:
        with open(path, 'w') as fh:
            fh.write(text)
if '--eigentrail' in sys.argv:
    import eigentrail as et
    for cap in (3, 4):
        r = et.track_rolling(S, list(range(1, T + 1)), tolerance=EPS, mode='point', lag_cap=cap,
                             founders=[{'date': 0, 'lens': 'covariance', 'ranks': [1]}], features=['x1', 'x2'],
                             units=['unit', 'unit'], frame='identity', lenses=('covariance',))
        assert et.check_rolling_lineage_json(r.request_json, r.report_json) is True
        parts = {p['date']: p for p in r.records('partitions')}
        for rec in r.records('founders'):
            if rec['kind'] != 'target': continue
            n = rec['node']; date = max(d for d, p in parts.items() if p['first_node'] <= n); rank = n - parts[date]['first_node'] + 1
            if date == T - 1:
                fam = {f['family']: (f['reach']['kind'], f['upper'].get('degrees')) for f in rec['families']}
                print('EigenTrail 0.3.0, point mode, cap %d: date 6 rank %d: %s' % (cap, rank, fam['line_only']))
