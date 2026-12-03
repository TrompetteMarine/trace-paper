"""pc1_control.py -- the first-component control of Section 5 (Supplement S6).

For each of the six Treasury designs of Table 1, the graph is built twice: with every rank (as in
term_structure.py) and with the first loadings only. The script records, for both, the least route cost from the
founder's first loading to the target's, and the through- and bypass thresholds and the class of every interior
first loading at the tabulated limits (20 degrees, and 30 degrees for the main design). It then reports whether
the first-loading graph reproduces every least route cost and every class: if it does, no reported result uses a
loading of another rank. Plain Python 3 and NumPy (trailcore and cases).

Writes replay/pc1_control_out.json; --check regenerates it in memory and requires equality with the file.
Run from the archive's top folder: python3 replay/pc1_control.py [--check]
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cases  # noqa: E402
import trailcore as tc  # noqa: E402

DESIGNS = [('main', 3, list(range(10)), 2, [20.0, 30.0]), ('L1', 3, list(range(10)), 1, [20.0]),
           ('L3', 3, list(range(10)), 3, [20.0]), ('bills_L2', 3, list(range(7)), 2, [20.0]),
           ('blocks24_L2', 2, list(range(10)), 2, [20.0]), ('blocks24_L3', 2, list(range(10)), 3, [20.0])]


def run():
    out = {}
    for name, years, cols, L, limits in DESIGNS:
        names, S = cases.treasury(years=years, cols=cols)
        T = len(S)
        lines, _ = tc.lines_of(S)
        first = {v: u for v, u in lines.items() if v[1] == 1}
        f, y = (1, 1), (T, 1)
        res = {}
        for label, L_lines in (('every_rank', lines), ('first_only', first)):
            th = tc.thresholds(L_lines, T, L, f, y, limits[0])
            rows = {('%s:1' % names[r['date'] - 1]): {'M': r['M'], 'A': r['A'],
                                                       'class': {('%g' % e): tc.classify(r['M'], r['A'], e)
                                                                 if th['B_fy'] <= e else 'unreachable'
                                                                 for e in limits}}
                    for r in th['rows'] if r['rank'] == 1}
            res[label] = {'B_fy': th['B_fy'], 'rows': rows}
        a, b = res['every_rank'], res['first_only']
        same_B = abs(a['B_fy'] - b['B_fy']) < 1e-9
        same_classes = all(a['rows'][k]['class'] == b['rows'][k]['class'] for k in a['rows'])
        differing = sorted(k for k in a['rows'] if abs(a['rows'][k]['M'] - b['rows'][k]['M']) > 1e-9
                           or abs(a['rows'][k]['A'] - b['rows'][k]['A']) > 1e-9)
        out[name] = {'blocks': T, 'cap': L, 'limits': limits, 'B_every_rank': a['B_fy'], 'B_first_only': b['B_fy'],
                     'same_least_route_cost': same_B, 'same_classes_at_limits': same_classes,
                     'first_loadings_with_different_thresholds': differing, 'every_rank': a['rows'],
                     'first_only': b['rows']}
    out['all_reproduced'] = all(out[n]['same_least_route_cost'] and out[n]['same_classes_at_limits']
                                for n, *_ in DESIGNS)
    return out


def clean(o):
    if isinstance(o, float):
        return None if o == math.inf else round(o, 6)
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    return o


if __name__ == '__main__':
    text = json.dumps(clean(run()), indent=1) + '\n'
    path = os.path.join(HERE, 'pc1_control_out.json')
    if '--check' in sys.argv:
        ok = os.path.exists(path) and open(path).read() == text
        print('pc1_control_out.json', 'equal' if ok else 'DIFFERS')
        sys.exit(0 if ok else 1)
    open(path, 'w').write(text)
    o = json.loads(text)
    for n, *_ in DESIGNS:
        d = o[n]
        print('%-12s B every rank %.4f, first only %.4f; classes %s; first loadings with other thresholds: %s'
              % (n, d['B_every_rank'], d['B_first_only'], 'same' if d['same_classes_at_limits'] else 'DIFFER',
                 ', '.join(d['first_loadings_with_different_thresholds']) or 'none'))
    print('all reproduced:', o['all_reproduced'])
