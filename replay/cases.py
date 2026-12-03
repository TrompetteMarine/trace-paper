"""cases.py -- the matrix sequences of the paper, built in one place for the later scripts.

  crossing13(phi)      the constructed crossing of Sections 1-4 (Supplement S5); phi rotates visit 11 in the plane;
  tail_flip(S, k, s)   Sigma_j -> D Sigma_j D for j > k, D = Q_k diag(s) Q_k' with Q_k the eigenframe of Sigma_k in
                       rank order (rank 1 first); Proposition 4;
  flip13()             the crossing with visit 13 reflected about visit 12's frame: s = (-1, +1, +1) flips visit
                       12's first axis R(22)e2 and keeps its second, the followed line R(22)e1, and e3;
  two_terminals()      the six-date example of Supplement S4;
  treasury(years, cols) the Treasury blocks of Section 5 (data file checked by its SHA-256).
Plain Python 3 and NumPy. The earlier scripts (crossing13.py, term_structure.py, ...) build the same matrices
themselves and are unchanged; family_from_eigentrail.py checks that the two constructions agree.
"""
import csv
import hashlib
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ALPHA = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 22, 36]
A1 = [7.2, 7.0, 6.7, 6.3, 5.8, 5.3, 4.9, 4.3, 3.8, 3.3, 2.8, 2.4, 2.0]
RAW = os.path.join(HERE, '..', 'data', 'raw', 'Irates_Rdatasets.csv')
SHA = 'ab78614d96a4690b1ebb3894f0975b76ee571fdd071e861d9d564d601601a1bb'
MATS = [1, 2, 3, 5, 6, 11, 12, 36, 60, 120]


def rot3(deg):
    t = math.radians(deg)
    return np.array([[math.cos(t), -math.sin(t), 0.0], [math.sin(t), math.cos(t), 0.0], [0.0, 0.0, 1.0]])


def sym(M):
    return (M + M.T) / 2


def crossing13(phi=0.0):
    al = list(ALPHA)
    al[10] = al[10] + phi
    return np.array([sym(rot3(a) @ np.diag([x, 9.2 - x, 0.8]) @ rot3(a).T) for a, x in zip(al, A1)])


def frame(M):
    """Orthonormal eigenvectors of M in rank order (rank 1 = largest eigenvalue) and the eigenvalues."""
    w, V = np.linalg.eigh(sym(M))
    o = np.argsort(w)[::-1]
    return V[:, o], w[o]


def tail_flip(S, k, s):
    """k is one-based; s a sign vector in rank order of Sigma_k."""
    Q, _ = frame(S[k - 1])
    D = Q @ np.diag(np.asarray(s, dtype=float)) @ Q.T
    out = np.array(S, dtype=float).copy()
    for j in range(k, len(S)):                         # zero-based j >= k is one-based j + 1 > k
        out[j] = sym(D @ S[j] @ D.T)
    return out, D


def flip13():
    return tail_flip(crossing13(), 12, (-1.0, 1.0, 1.0))


def two_terminals():
    def cov(i):
        a = math.radians(18 * (i - 1))
        R = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
        return R @ np.diag([4.0, 1.0]) @ R.T
    return np.array([sym(cov(i)) for i in range(1, 7)])


def treasury(years=3, cols=None, first=1952, last=1988):
    raw = open(RAW, 'rb').read()
    assert hashlib.sha256(raw).hexdigest() == SHA, 'data file differs from the recorded one'
    rows = list(csv.reader(raw.decode().splitlines()))
    X = np.array([[float(x) for x in r[1:]] for r in rows[1:]])
    months = [(1946 + (11 + k) // 12, (11 + k) % 12 + 1) for k in range(X.shape[0])]
    cols = list(range(10)) if cols is None else cols
    D = np.diff(X, axis=0)
    dm = months[1:]
    names, out = [], []
    for y0 in range(first, last + 1, years):
        idx = [j for j, (y, m) in enumerate(dm) if y0 <= y < y0 + years]
        assert len(idx) == 12 * years
        names.append('%d-%d' % (y0, y0 + years - 1))
        out.append(sym(np.cov(D[idx][:, cols].T, ddof=1)))
    return names, np.array(out)
