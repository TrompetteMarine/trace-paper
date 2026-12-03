"""Software cross-check of Section 7 and Supplement S8: the ten-date 2 x 2 example (Supplement S8.1) through
EigenTrail 0.3.0, conditional mode with a stipulated Thompson radius
rho = 0.1, turn limit 20 degrees, lag caps 1 and 2, founder date 1 (zero-based slot 0), rank 1.
Needs CPython 3.14 and eigentrail==0.3.0 (PyPI; manylinux wheel sha256 69304db0...5827).
Prints, for dates 9 and 10 and each policy family, the reach verdict and its lower and upper bottlenecks, the
direct comparison with the founder, and the recorded witness paths."""
import math
import numpy as np
import eigentrail as et

DATES = [(0, math.log(10)), (14, math.log(10)), (28, math.log(10)), (42, math.log(10)), (42, math.log(2)),
         (132, math.log(2)), (42, 0.15), (42, math.log(2)), (42, math.log(5)), (42, math.log(10))]
def rot(d):
    a = math.radians(d); return np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
S = np.empty((10, 2, 2))
for t, (phi, h) in enumerate(DATES):
    M = rot(phi) @ np.diag([math.sqrt(10) * math.exp(h / 2), math.sqrt(10) * math.exp(-h / 2)]) @ rot(phi).T
    S[t] = (M + M.T) / 2

for cap in (2, 1):
    res = et.track_rolling(S, list(range(1, 11)), tolerance=20.0, mode='conditional', lag_cap=cap,
                           founders=[{'date': 0, 'lens': 'covariance', 'ranks': [1]}],
                           features=['x1', 'x2'], units=['unit', 'unit'], frame='identity',
                           lenses=('covariance',), rho=0.1, joint_event='stipulated joint event',
                           radius_provider='stipulated rho = 0.1')
    assert et.check_rolling_lineage_json(res.request_json, res.report_json) is True
    label = {}
    for p in res.records('partitions'):
        st = p['state']
        if st['kind'] == 'groups':
            for i, rk in enumerate(st['ranks']):
                label[p['first_node'] + i] = '%d:%s' % (p['date'] + 1, ','.join(str(x + 1) for x in range(rk[0], rk[1])))
    print('lag cap', cap)
    for r in res.records('founders'):
        if r['kind'] != 'target' or r['node'] not in label or int(label[r['node']].split(':')[0]) < 9:
            continue
        d = r['direct']
        print('  %s  direct %s %s' % (label[r['node']], d.get('verdict'), [round(x, 2) for x in d['method_bracket']['range']]))
        for f in r['families']:
            print('      %-22s %-11s lower %s upper %s' % (f['family'], f['reach']['kind'],
                  f['lower'].get('degrees'), f['upper'].get('degrees')))
    for p in res.records('paths'):
        if label.get(p['target'], '').startswith('10:'):
            print('  path', p['family'], p['side'], round(p['cost'], 6), [label.get(n, 'block') for n in p['nodes']])
