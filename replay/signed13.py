"""signed13.py -- signed transitions on the constructed crossing and its reflection (Section 4.2, Supplements S2.3 and S5).

For full eigenframes Q_i in rank order, R_i = Q_i' Q_{i+1}. The script checks that
  (i)   R_i R_{i+1} = Q_i' Q_{i+2} for random column signs of every frame (the signs of the middle frame cancel);
  (ii)  every unsigned adjacent matrix |R_i| is the same for the crossing and its reflection about visit 12's frame;
  (iii) with the frame D Q_13 at visit 13, the reflected R_12 equals diag(s) R_12;
  (iv)  the entry of |R_11 R_12| for the followed line (rank 2 at visits 11, 12 and 13) is cos 26 deg before the
        reflection and cos 2 deg after it.
Writes signed13_out.json. Plain Python 3 and NumPy.
  python3 replay/signed13.py           write signed13_out.json
  python3 replay/signed13.py --check   require signed13_out.json to equal what this script writes
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cases  # noqa: E402


def main():
    S = cases.crossing13()
    Sf, D = cases.flip13()
    Q = [cases.frame(M)[0] for M in S]
    Qf = [cases.frame(M)[0] for M in Sf]
    s = np.array([-1.0, 1.0, 1.0])
    rng = np.random.default_rng(20261206)
    worst = 0.0
    for _ in range(200):
        QQ = [q @ np.diag(rng.choice([-1.0, 1.0], 3)) for q in Q]
        for i in range(11):
            P = (QQ[i].T @ QQ[i + 1]) @ (QQ[i + 1].T @ QQ[i + 2])
            worst = max(worst, float(np.max(np.abs(P - QQ[i].T @ QQ[i + 2]))))
    adj = max(float(np.max(np.abs(np.abs(Q[i].T @ Q[i + 1]) - np.abs(Qf[i].T @ Qf[i + 1])))) for i in range(12))
    step = float(np.max(np.abs(Q[11].T @ (D @ Q[12]) - np.diag(s) @ (Q[11].T @ Q[12]))))
    before = float(abs(((Q[10].T @ Q[11]) @ (Q[11].T @ Q[12]))[1, 1]))
    after = float(abs(((Qf[10].T @ Qf[11]) @ (Qf[11].T @ Qf[12]))[1, 1]))
    out = {
        'product_identity_worst': '%.1e' % worst,
        'unsigned_adjacent_worst': '%.1e' % adj,
        'reflected_step_minus_diag_s_times_original': '%.1e' % step,
        'followed_entry_before': round(before, 9),
        'followed_entry_after': round(after, 9),
        'cos26': round(math.cos(math.radians(26)), 9),
        'cos2': round(math.cos(math.radians(2)), 9),
    }
    ok = (worst < 1e-12 and adj < 1e-12 and step < 1e-12 and abs(before - math.cos(math.radians(26))) < 1e-12
          and abs(after - math.cos(math.radians(2))) < 1e-12)
    out['verdict'] = 'holds' if ok else 'FAILS'
    return out


if __name__ == '__main__':
    res = main()
    text = json.dumps(res, indent=1, sort_keys=True) + '\n'
    path = os.path.join(HERE, 'signed13_out.json')
    if '--check' in sys.argv:
        same = os.path.exists(path) and open(path).read() == text
        print('signed13_out.json', 'equal' if same else 'DIFFERS')
        sys.exit(0 if same else 1)
    open(path, 'w').write(text)
    print(res['verdict'], res['followed_entry_before'], res['followed_entry_after'])
