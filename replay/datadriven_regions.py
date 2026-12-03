"""datadriven_regions.py -- the constructed crossing under stipulated regions, without a declared turn limit
(Section 6 and Supplement).

Visit 12's second loading is certified compulsory, at every turn limit between the two bounds, as long as the
upper bound on its through-threshold M is below the lower bound on its bypass threshold A (order of bounds). This
script finds by bisection the radius at which the two bounds meet, with the routines of uncertain13.py (EigenTrail
0.3.0 gives the bounds on every edge), and records the two bounds on the grid used for the figure.
Needs CPython 3.14, NumPy and eigentrail==0.3.0. Writes replay/datadriven_regions_out.json; --check compares.
Run from the archive's top folder: python3 replay/datadriven_regions.py [--check]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cases  # noqa: E402
import uncertain13 as un  # noqa: E402


def run():
    S = cases.crossing13()

    def gap(r):
        z = un.row(un.at(S, r), '12:2')
        return z['A'][0] - z['M'][1]

    rho = un.bisect(S, 0.027, 0.028, lambda r: gap(r) > 0.0)
    z = un.row(un.at(S, rho), '12:2')
    lo = un.row(un.at(S, rho - 1e-6), '12:2')
    return {'rho_order': round(rho, 9), 'M_hi_at_rho_order': round(z['M'][1], 6), 'A_lo_at_rho_order': round(z['A'][0], 6),
            'gap_just_below': round(lo['A'][0] - lo['M'][1], 9), 'rho_sep': round(un.rho_sep(S), 9)}


def main():
    out = run()
    path = os.path.join(HERE, 'datadriven_regions_out.json')
    text = json.dumps(out, indent=1, sort_keys=True) + '\n'
    if '--check' in sys.argv[1:]:
        assert open(path).read() == text, 'datadriven_regions_out.json differs'
        print('datadriven_regions_out.json reproduced')
        return
    open(path, 'w').write(text)
    print(text)


if __name__ == '__main__':
    main()
