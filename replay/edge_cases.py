#!/usr/bin/env python3
"""Small cases with known answers (Supplement B4): what the paper's routines return where a least cost is attained
twice, where a date has one line, and where a target cannot be reached; and three examples of the text.

  python3 replay/edge_cases.py [--eigentrail] [--check]

Writes replay/edge_cases_out.json; with --check it recomputes the cases and requires them to equal that file (floats
within 1e-9). Every case also asserts its answer. NumPy; with --eigentrail, EigenTrail 0.3.0 for the last case.

1. tie            diag(2,1), then a matrix whose two lines are both 45 degrees from the first loading: the date is
                  tied, both ranks are named and none is carried (Proposition 1).
2. one line       two positive 1 x 1 matrices: the only line is carried, with an unbounded window.
3. planar skip    Proposition 5 in the plane: turns of 60 and 60 degrees give a skip of 0 or 60, never 90; the
                  crossing's 12 and 14 degrees give 2 or 26.
4. three dates    leading lines at 0, 8 and -8 degrees, visit cap two (Supplement S2.1): least costs 8 and 82 at
                  the second date, 8 and 74 at the third; the two carried loadings are 16 degrees apart.
5. four dates     the experiment's bounds with an unresolved rank (Supplement, the experiment): lower cost 0 and
                  upper cost 90 degrees, while a sequence inside the regions has no route; so an upper cost of 90
                  degrees claims nothing.
6. no route       (--eigentrail) a target of lines that no route reaches, through EigenTrail and the adapter of
                  family_from_eigentrail.py: an infinite least cost, and an infinite least turn leaving the cut.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'experiment'))
import datadriven as dd          # noqa: E402
import mc_core as mc             # noqa: E402
import trailcore as tc           # noqa: E402


def rotated(deg, lam=(2.0, 1.0)):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    Q = np.array([[c, -s], [s, c]])
    return Q @ np.diag(lam) @ Q.T


def line(deg):
    return np.array([math.cos(math.radians(deg)), math.sin(math.radians(deg))])


def planar_skips(alpha, beta):
    """Turns between the outer lines when the middle line is at 0 and the outer ones at +-alpha and +-beta."""
    return sorted({round(tc.turn(line(a), line(b)), 9) for a in (alpha, -alpha) for b in (beta, -beta)})


def cases(with_eigentrail):
    out = {}
    w = dd.windows([np.diag([2.0, 1.0]), np.array([[1.5, 0.5], [0.5, 1.5]])], 2, (1, 1))[0]
    d = w['dates'][0]
    assert d['status'] == 'tied' and d['rank'] is None and d['tied_ranks'] == [1, 2] and d['lo'] == d['hi'] == 45.0
    assert w['ranks'] == [None] and not w['window_nonempty']
    out['tie'] = {'dates': w['dates'], 'ranks': w['ranks'], 'window': w['window'], 'window_nonempty': w['window_nonempty']}

    rotated_tie, _ = dd.windows([rotated(13), rotated(58)], 2, (1, 1))
    assert all(rotated_tie[k] == v for k, v in out['tie'].items()), rotated_tie
    for offset, rank in ((-1e-7, 1), (1e-7, 2)):
        nearby, _ = dd.windows([rotated(13), rotated(58 + offset)], 2, (1, 1))
        assert nearby['ranks'] == [rank] and nearby['window_nonempty'], nearby

    w = dd.windows([np.array([[2.0]]), np.array([[3.0]])], 2, (1, 1))[0]
    d = w['dates'][0]
    assert d['status'] == 'carried' and d['rank'] == 1 and d['lo'] == 0.0 and d['hi'] is None
    assert w['window'] == [0.0, None] and w['window_nonempty']
    out['one_line'] = {'dates': w['dates'], 'ranks': w['ranks'], 'window': w['window'], 'window_nonempty': w['window_nonempty']}

    out['planar_skip'] = {'60_60': planar_skips(60, 60), '12_14': planar_skips(12, 14)}
    assert out['planar_skip'] == {'60_60': [0.0, 60.0], '12_14': [2.0, 26.0]}

    S = [rotated(0), rotated(8), rotated(-8)]
    w, (lines, V, E, B) = dd.windows(S, 2, (1, 1))
    costs = {'%d:%d' % v: round(B[v], 9) for v in sorted(V) if v[0] > 1}
    apart = round(tc.turn(lines[(2, 1)], lines[(3, 1)]), 9)
    assert costs == {'2:1': 8.0, '2:2': 82.0, '3:1': 8.0, '3:2': 74.0} and w['ranks'] == [1, 1] and apart == 16.0
    assert w['window'] == [8.0, 74.0]             # at a limit of 10 each later date has one descendant, 16 apart
    out['three_dates'] = {'costs': costs, 'ranks': w['ranks'], 'window': w['window'], 'carried_loadings_apart': apart}

    rho, end, mid, tie = 0.02, np.diag([4.0, 2.0, 1.0]), np.diag([3.01, 3.0, 1.0]), np.diag([3.0, 3.0, 1.0])
    values, axes = mc.leading(np.array([[end, mid, mid, end]]))
    lo1, hi1, lo2, hi2, resolved = mc.region_bounds(values, axes, rho)
    lower = float(mc.forward_pass(lo1, lo2)[0, -1, 0])
    upper = float(mc.forward_pass(hi1, hi2)[0, -1, 0])
    inside = float(np.max(np.abs(np.log(np.diag(mid) / np.diag(tie)))))      # Thompson distance of the two diagonal matrices
    assert lower == 0.0 and upper == 90.0 and inside < rho
    assert not bool(resolved[0, 1, 0]) and not bool(resolved[0, 2, 0]) and bool(resolved[0, 0, 0]) and bool(resolved[0, 3, 0])
    out['four_dates'] = {'rho': rho, 'lower_cost': lower, 'upper_cost': upper, 'distance_to_the_tie': round(inside, 12),
                         'true_cost_of_the_tie_sequence': 'inf',
                         'reading': 'an upper cost of 90 degrees claims nothing: the sequence with diag(3,3,1) at the two '
                                    'interior dates lies in the regions and has no line there, so no route'}
    if with_eigentrail:
        import family_from_eigentrail as fe
        S = [np.diag([4.0, 2.0]), 3.0 * np.eye(2), 3.0 * np.eye(2), np.diag([4.0, 2.0])]
        res = fe.family(S, 2, 20.0, (1, 1), (4, 1))[0]
        assert res['B_fy'] == [fe.INF, fe.INF] and res['cut']['least_lower_turn_leaving'] == fe.INF
        out['no_route'] = {'B_fy': ['inf', 'inf'], 'least_lower_turn_leaving_the_cut': 'inf', 'cut_size': res['cut']['size'],
                           'all_lines': res['all_lines']}
    return out


def differs(a, b, where=''):
    if isinstance(a, dict) and isinstance(b, dict):
        if a.keys() != b.keys():
            return where + ': keys'
        return next((d for d in (differs(a[k], b[k], where + '/' + k) for k in a) if d), None)
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return where + ': lengths'
        return next((d for d in (differs(x, y, '%s/%d' % (where, i)) for i, (x, y) in enumerate(zip(a, b))) if d), None)
    if isinstance(a, float) and isinstance(b, float):
        return None if abs(a - b) <= 1e-9 * max(1.0, abs(a), abs(b)) else '%s: %r stored, %r computed' % (where, a, b)
    return None if type(a) is type(b) and a == b else '%s: %r stored, %r computed' % (where, a, b)


if __name__ == '__main__':
    with_et = '--eigentrail' in sys.argv
    out = json.loads(json.dumps(cases(with_et)))
    path = os.path.join(HERE, 'edge_cases_out.json')
    if '--check' in sys.argv:
        stored = json.load(open(path))
        if not with_et:
            stored.pop('no_route', None)
        d = differs(stored, out)
        if d:
            sys.exit('edge_cases_out.json differs from what this script computes at ' + d)
        print('edge_cases_out.json reproduced: %d cases, every asserted answer holds' % len(out))
    else:
        if not with_et and os.path.exists(path):          # keep the stored case that needs EigenTrail
            old = json.load(open(path))
            if 'no_route' in old:
                out['no_route'] = old['no_route']
        json.dump(out, open(path, 'w'), indent=1)
        print('wrote edge_cases_out.json: %d cases' % len(out))
