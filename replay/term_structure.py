"""term_structure.py -- the application of Section 5: thirteen three-year covariance matrices of US Treasury
zero-coupon yield changes, 1952-1990.

Data. McCulloch and Kwon (1993), "U.S. term structure data, 1947-1991", Ohio State University working paper,
as distributed in the R package Ecdat (data set Irates) and mirrored by Rdatasets:
  https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/master/csv/Ecdat/Irates.csv
  sha256 ab78614d96a4690b1ebb3894f0975b76ee571fdd071e861d9d564d601601a1bb (data/raw/Irates_Rdatasets.csv)
531 month-end observations, December 1946 to February 1991, of zero-coupon yields in percent per year at
maturities of 1, 2, 3, 5, 6, 11, 12, 36, 60 and 120 months.

Design, fixed before any threshold was computed on these blocks (Section 5):
  * monthly first differences of the ten yields, in percentage points;
  * thirteen non-overlapping calendar blocks of 36 months, 1952-1954, 1955-1957, ..., 1988-1990, starting after
    the Treasury-Federal Reserve Accord of March 1951;
  * Sigma_i = sample covariance (divisor n - 1) of the 36 changes of block i;
  * visit cap L = 2 (blocks at most two positions apart), every rank, turn limit 20 degrees;
  * founder: rank 1 of 1952-1954; target: rank 1 of 1988-1990.
Sensitivity (Supplement S6): visit caps 1 and 3; the seven bill maturities alone; 24-month blocks 1952-1989.

Writes replay/term_structure_out.json and data/ts_*.tex. With --eigentrail it repeats the reach computation with
EigenTrail 0.3.0 in point mode. Run from the archive's top folder: python3 replay/term_structure.py [--eigentrail]
"""
import csv
import hashlib
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import trailcore as tc  # noqa: E402

RAW = os.path.join(HERE, '..', 'data', 'raw', 'Irates_Rdatasets.csv')
SHA = 'ab78614d96a4690b1ebb3894f0975b76ee571fdd071e861d9d564d601601a1bb'
MATS = [1, 2, 3, 5, 6, 11, 12, 36, 60, 120]
EPS = 20.0


def load():
    raw = open(RAW, 'rb').read()
    assert hashlib.sha256(raw).hexdigest() == SHA, 'data file differs from the recorded one'
    rows = list(csv.reader(raw.decode().splitlines()))
    assert rows[0] == ['rownames'] + ['r%d' % m for m in MATS]
    X = np.array([[float(x) for x in r[1:]] for r in rows[1:]])
    months = [(1946 + (11 + k) // 12, (11 + k) % 12 + 1) for k in range(X.shape[0])]
    assert months[0] == (1946, 12) and months[-1] == (1991, 2) and len(months) == 531
    return X, months


def blocks(X, months, years, first, last, cols):
    D = np.diff(X, axis=0)
    dm = months[1:]                                   # a change is dated by the month it ends in
    out = []
    for y0 in range(first, last + 1, years):
        idx = [j for j, (y, m) in enumerate(dm) if y0 <= y < y0 + years]
        assert len(idx) == 12 * years, (y0, len(idx))
        out.append(('%d-%d' % (y0, y0 + years - 1), np.cov(D[idx][:, cols].T, ddof=1)))
    return out


def analyse(B, L, eps=EPS):
    names = [n for n, _ in B]
    S = [s for _, s in B]
    T = len(S)
    lines, vals = tc.lines_of(S)
    f, y = (1, 1), (T, 1)
    th = tc.thresholds(lines, T, L, f, y, eps)
    res = {'names': names, 'L': L, 'eps': eps, 'B_fy': th['B_fy'],
           'direct': tc.turn(lines[f], lines[y]),
           'route': ['%s:%d' % (names[v[0] - 1], v[1]) for v in tc.route(lines, T, L, f, y)]
           if th['B_fy'] < math.inf else None,
           'reach_profile': [th['B_f'][(i, 1)] for i in range(1, T + 1)],
           'direct_profile': [tc.turn(lines[f], lines[(i, 1)]) for i in range(1, T + 1)],
           'rows': [dict(r, name=names[r['date'] - 1]) for r in th['rows']],
           'adjacent_pc1_turns': [tc.turn(lines[(i, 1)], lines[(i + 1, 1)]) for i in range(1, T)],
           'shares': [[vals[(i, k)] / float(np.trace(S[i - 1])) for k in (1, 2, 3)] for i in range(1, T + 1)],
           'pc1': [], 'gaps12': [vals[(i, 1)] / vals[(i, 2)] for i in range(1, T + 1)]}
    for i in range(1, T + 1):
        u = lines[(i, 1)]
        u = u * (1.0 if u.sum() >= 0 else -1.0)       # sign fixed for display only: a loading is a line
        res['pc1'].append([float(x) for x in u])
    # exclusion cut when the target is unreachable: vertices reachable within eps, and the least turn leaving them
    if th['B_fy'] > eps:
        R = {v for v, b in th['B_f'].items() if b <= eps}
        cut = min(w for (a, b), w in th['edges'].items() if a in R and b not in R)
        res['cut_size'] = len(R)
        res['cut_min_turn'] = cut
        res['cut_last_dates'] = sorted({names[v[0] - 1] for v in R})
    return res, lines, S


def clean(o):
    if isinstance(o, float):
        return None if o == math.inf else round(o, 6)
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    return o


X, months = load()
ALL, BILLS = list(range(10)), list(range(7))
main_blocks = blocks(X, months, 3, 1952, 1988, ALL)
out = {'design': {'blocks': '36 months, 1952-1954 to 1988-1990', 'maturities_months': MATS, 'L': 2, 'eps': EPS,
                  'founder': '1952-1954:1', 'target': '1988-1990:1', 'data_sha256': SHA}}
main, lines, S = analyse(main_blocks, 2)
out['main'] = main
out['sensitivity'] = {}
for L in (1, 3):
    out['sensitivity']['L%d' % L] = analyse(main_blocks, L)[0]
out['sensitivity']['bills_L2'] = analyse(blocks(X, months, 3, 1952, 1988, BILLS), 2)[0]
out['sensitivity']['blocks24_L2'] = analyse(blocks(X, months, 2, 1952, 1988, ALL), 2)[0]
out['sensitivity']['blocks24_L3'] = analyse(blocks(X, months, 2, 1952, 1988, ALL), 3)[0]
CHECK = '--check' in sys.argv          # write nothing; require the file on disk to equal what is computed
if not CHECK:
    with open(os.path.join(HERE, 'term_structure_out.json'), 'w') as fh:
        json.dump(clean(out), fh, indent=1)

m = main
print('main: B(f,y) = %.4f  direct = %.4f' % (m['B_fy'], m['direct']))
print('route:', m['route'])
print('adjacent PC1 turns:', ['%.2f' % t for t in m['adjacent_pc1_turns']])
print('PC1 shares:', ['%.1f' % (100 * s[0]) for s in m['shares']])
print('reach profile:', ['%.2f' % b for b in m['reach_profile']])
for r in m['rows']:
    if r['rank'] == 1 or r['class'] in ('compulsory', 'optional'):
        print('  %s:%d  M = %6.2f  A = %6.2f  %s' % (r['name'], r['rank'], r['M'], r['A'], r['class']))
for k, v in out['sensitivity'].items():
    comp = ['%s:%d' % (r['name'], r['rank']) for r in v['rows'] if r['class'] == 'compulsory']
    print('%-12s B = %6.2f direct = %6.2f compulsory: %s' % (k, v['B_fy'], v['direct'], comp))

if '--eigentrail' in sys.argv:
    import eigentrail as et
    SS = np.array([(s + s.T) / 2 for s in S])
    rep = et.track_rolling(SS, list(range(1, len(SS) + 1)), tolerance=EPS, mode='point', lag_cap=2,
                           founders=[{'date': 0, 'lens': 'covariance', 'ranks': [1]}],
                           features=['m%d' % k for k in MATS], units=['percentage points'] * 10,
                           frame='identity', lenses=('covariance',))
    assert et.check_rolling_lineage_json(rep.request_json, rep.report_json) is True
    parts = {p['date']: p for p in rep.records('partitions')}
    got = None
    for rec in rep.records('founders'):
        if rec['kind'] != 'target':
            continue
        n = rec['node']
        date = max(d for d, p in parts.items() if p['first_node'] <= n)
        if date == len(SS) - 1 and n - parts[date]['first_node'] == 0:
            fam = {f['family']: (f['reach']['kind'], f['upper'].get('degrees')) for f in rec['families']}
            got = fam['line_only']
    print('EigenTrail 0.3.0 point mode: 1988-1990:1 reach %s, bottleneck %s' % got)
    out['eigentrail_0_3_0'] = list(got)
    if not CHECK:
        with open(os.path.join(HERE, 'term_structure_out.json'), 'w') as fh:
            json.dump(clean(out), fh, indent=1)

if CHECK:
    disk = json.load(open(os.path.join(HERE, 'term_structure_out.json')))
    if '--eigentrail' not in sys.argv:          # without the release, compare everything but its record
        disk.pop('eigentrail_0_3_0', None)
    assert json.dumps(disk, indent=1) == json.dumps(clean(out), indent=1), 'term_structure_out.json differs'
    print('check: term_structure_out.json reproduced' + ('' if '--eigentrail' in sys.argv else ' (without the EigenTrail record)'))
