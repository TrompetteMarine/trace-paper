"""break1985.py -- the August 1985 break in the Treasury data (Section 5, Supplement S6).

The source fits each month's zero-coupon curve to coupon bond prices. Before August 1985 callable bonds were used,
treated as if non-callable, and from then on they were not used; the source gives August 1985 under both
constructions and advises treating that month as a break. The copy used here has one curve per month, so the only
monthly changes that can mix the two constructions are the change from July to August 1985 and the change from
August to September 1985. This script omits those two changes and recomputes the six designs of Table 1:
the 1985-87 block from 34 changes (three-year designs) and the 1984-85 block from 22 (two-year designs); every
other block is unchanged. It reports, for each design, the least route cost, the direct turn and the classes of
the interior first loadings at the limits of Table 1, before and after.

Writes replay/break1985_out.json and data/ts_break.tex.
  python3 replay/break1985.py           write both
  python3 replay/break1985.py --check   require both to equal what this script writes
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
OMIT = ((1985, 8), (1985, 9))                       # changes ending in August and in September 1985
DESIGNS = [('main', 3, list(range(10)), 2, (20.0, 30.0), 'three years, all ten, cap 2'),
           ('L1', 3, list(range(10)), 1, (20.0,), 'three years, all ten, cap 1'),
           ('L3', 3, list(range(10)), 3, (20.0,), 'three years, all ten, cap 3'),
           ('bills_L2', 3, list(range(7)), 2, (20.0,), 'three years, seven bills, cap 2'),
           ('blocks24_L2', 2, list(range(10)), 2, (20.0,), 'two years, all ten, cap 2'),
           ('blocks24_L3', 2, list(range(10)), 3, (20.0,), 'two years, all ten, cap 3')]


def load():
    raw = open(RAW, 'rb').read()
    assert hashlib.sha256(raw).hexdigest() == SHA, 'data file differs from the recorded one'
    rows = list(csv.reader(raw.decode().splitlines()))
    X = np.array([[float(x) for x in r[1:]] for r in rows[1:]])
    months = [(1946 + (11 + k) // 12, (11 + k) % 12 + 1) for k in range(X.shape[0])]
    assert months[464] == (1985, 8) and len(months) == 531
    return X, months


def blocks(X, months, years, cols, omit):
    D = np.diff(X, axis=0)
    dm = months[1:]
    names, S, sizes = [], [], []
    for y0 in range(1952, 1989, years):
        idx = [j for j, (y, m) in enumerate(dm) if y0 <= y < y0 + years and (y, m) not in omit]
        names.append('%d-%d' % (y0, y0 + years - 1))
        sizes.append(len(idx))
        M = np.cov(D[idx][:, cols].T, ddof=1)
        S.append((M + M.T) / 2)
    return names, S, sizes


def short(name):
    a, b = name.split('-')
    return '%s--%s' % (a, b[2:])


def analyse(names, S, L, epss):
    T = len(S)
    lines, _ = tc.lines_of(S)
    f, y = (1, 1), (T, 1)
    th = tc.thresholds(lines, T, L, f, y, epss[0])
    res = {'B': th['B_fy'], 'direct': tc.turn(lines[f], lines[y]), 'classes': {}}
    for eps in epss:
        comp = [short(names[r['date'] - 1]) for r in th['rows'] if r['rank'] == 1
                and tc.classify(r['M'], r['A'], eps) == 'compulsory']
        absn = [short(names[r['date'] - 1]) for r in th['rows'] if r['rank'] == 1
                and tc.classify(r['M'], r['A'], eps) == 'absent']
        other = [r for r in th['rows'] if r['rank'] != 1 and tc.classify(r['M'], r['A'], eps) in ('compulsory', 'optional')]
        res['classes']['%g' % eps] = {'compulsory': comp, 'absent': absn, 'other_ranks_used': len(other)}
    return res


def main():
    X, months = load()
    out = {'omitted_changes': ['1985-07 to 1985-08', '1985-08 to 1985-09'], 'designs': {}}
    TS = json.load(open(os.path.join(HERE, 'term_structure_out.json')))
    stored = dict(TS['sensitivity'], main=TS['main'])
    for key, years, cols, L, epss, label in DESIGNS:
        n0, S0, z0 = blocks(X, months, years, cols, ())
        n1, S1, z1 = blocks(X, months, years, cols, OMIT)
        a, b = analyse(n0, S0, L, epss), analyse(n1, S1, L, epss)
        assert abs(a['B'] - stored[key]['B_fy']) < 1e-6, key        # the base agrees with term_structure.py
        changed = [n0[i] for i in range(len(n0)) if z0[i] != z1[i]]
        out['designs'][key] = {'label': label, 'blocks_changed': changed, 'B_before': round(a['B'], 6),
                               'B_after': round(b['B'], 6), 'change': round(b['B'] - a['B'], 6),
                               'direct_before': round(a['direct'], 6), 'direct_after': round(b['direct'], 6),
                               'classes_before': a['classes'], 'classes_after': b['classes'],
                               'classes_same': a['classes'] == b['classes']}
    d = out['designs']
    out['largest_change_of_B'] = round(max(abs(v['change']) for v in d.values()), 6)
    # the comparison that sets both the bypass threshold of 1964-66 and the through-threshold of 1961-63
    n0, S0, _ = blocks(X, months, 3, list(range(10)), ())
    lines, _ = tc.lines_of(S0)
    t = tc.turn(lines[(4, 1)], lines[(6, 1)])
    rows = {(r['name'], r['rank']): r for r in TS['main']['rows']}
    assert abs(t - rows[('1964-1966', 1)]['A']) < 1e-6 and abs(t - rows[('1961-1963', 1)]['M']) < 1e-6
    out['turn_1961_63_to_1967_69'] = round(t, 6)
    out['every_class_same'] = all(v['classes_same'] for v in d.values())
    return out


def table(out):
    rows = ['% generated by replay/break1985.py from replay/break1985_out.json -- do not edit.']
    for key, years, cols, L, epss, label in DESIGNS:
        v = out['designs'][key]
        blocks_, mats, cap = label.split(', ')
        rows.append('%s & %s & %s & %.2f & %.2f & %s\\\\' % (blocks_, mats, cap.replace('cap ', ''),
                                                             v['B_before'], v['B_after'],
                                                             'same' if v['classes_same'] else 'changed'))
    return '\n'.join(rows) + '\n'


if __name__ == '__main__':
    res = main()
    text = json.dumps(res, indent=1, sort_keys=True) + '\n'
    tab = table(res)
    pj, pt = os.path.join(HERE, 'break1985_out.json'), os.path.join(HERE, '..', 'data', 'ts_break.tex')
    if '--check' in sys.argv:
        ok = (os.path.exists(pj) and open(pj).read() == text and os.path.exists(pt) and open(pt).read() == tab)
        print('break1985_out.json and data/ts_break.tex', 'equal' if ok else 'DIFFER')
        sys.exit(0 if ok else 1)
    open(pj, 'w').write(text)
    open(pt, 'w').write(tab)
    for k, v in res['designs'].items():
        print('%-12s B %.6f -> %.6f  classes %s  blocks %s' % (k, v['B_before'], v['B_after'],
                                                              'same' if v['classes_same'] else 'CHANGED', v['blocks_changed']))
