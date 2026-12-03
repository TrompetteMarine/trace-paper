"""edges13.py -- the comparisons into the target of the crossing (Figure 2, Supplement S5).

Lists the turn of every eligible edge into visit 13's second loading, the target of Sections 1-4, from the three
loadings of visit 11 (the comparisons that span visit 12) and from those of visit 12, on the crossing and on its
reflection after visit 12 (Proposition 4). These are the numbers behind 'the cheapest of the three comparisons that
span visit 12 turns by 26 degrees, the others by 64 and 90' and 'the other loadings of visit 12 are at least 76
degrees from the target'. Plain Python 3 and NumPy (cases and trailcore).

Writes replay/edges13_out.json; --check regenerates it in memory and requires equality with the file.
Run from the archive's top folder: python3 replay/edges13.py [--check]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cases  # noqa: E402
import trailcore as tc  # noqa: E402


def into_target(S):
    lines, _ = tc.lines_of(S)
    y = (13, 2)
    return {'%d:%d' % (i, k): round(tc.turn(lines[(i, k)], lines[y]), 6) for i in (11, 12) for k in (1, 2, 3)}


def run():
    crossing = into_target(cases.crossing13())
    reflected = into_target(cases.flip13()[0])
    span = sorted(crossing['11:%d' % k] for k in (1, 2, 3))
    return {'target': '13:2', 'crossing': crossing, 'reflected': reflected,
            'crossing_span_12_sorted': span,
            'crossing_other_visit12_min': min(crossing['12:1'], crossing['12:3'])}


if __name__ == '__main__':
    text = json.dumps(run(), indent=1, sort_keys=True) + '\n'
    path = os.path.join(HERE, 'edges13_out.json')
    if '--check' in sys.argv:
        ok = os.path.exists(path) and open(path).read() == text
        print('edges13_out.json', 'equal' if ok else 'DIFFERS')
        sys.exit(0 if ok else 1)
    open(path, 'w').write(text)
    print(text)
