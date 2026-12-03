"""trailcore.py -- the exact-matrix computations of Section 3, written once and used by every replay script.

Given dated symmetric matrices, a visit cap L, a founder f and a target y, it builds the vertices (date, rank)
of simple eigenvalues, the eligible edges (1 <= j - i <= L, every pair of ranks), their turns (angle between
lines, degrees), and computes
  * B(f, .) by the forward minimum-of-maxima pass and B(., y) by the backward pass;
  * for every interior vertex z: M_z = max{B(f,z), B(z,y)} and A_z by Proposition 2 (bypass by date);
  * A_z a second time by deleting z and rerunning the forward pass on G - z (independent check);
  * the class of z at a turn limit eps (Proposition 1);
  * adjacent overlap matching: at each step the permutation maximising sum_k |u_k' v_pi(k)| (brute force).
Plain Python 3 and NumPy; no randomness. Labels are one-based (date i, rank k), rank 1 the largest eigenvalue.
"""
import itertools
import math

import numpy as np


def lines_of(S, gap_tol=1e-9):
    """Unit eigenvectors of each matrix, by rank; asserts that every eigenvalue is simple."""
    out, vals = {}, {}
    for i, M in enumerate(S, start=1):
        w, V = np.linalg.eigh((M + M.T) / 2)
        order = np.argsort(w)[::-1]
        w = w[order]
        assert np.all(np.diff(-w) > gap_tol * max(1.0, abs(w[0]))), 'repeated eigenvalue at date %d' % i
        for k, j in enumerate(order, start=1):
            out[(i, k)] = V[:, j]
            vals[(i, k)] = float(w[k - 1])
    return out, vals


def turn(u, v):
    """Angle between the lines span(u) and span(v), in degrees, in [0, 90]."""
    c = min(1.0, abs(float(u @ v)))
    return math.degrees(math.acos(c))


def graph(lines, T, L):
    V = sorted(lines)
    E = {(a, b): turn(lines[a], lines[b]) for a in V for b in V if 1 <= b[0] - a[0] <= L}
    return V, E


def forward(V, E, f, skip=None):
    B = {v: math.inf for v in V}
    B[f] = 0.0
    for v in V:                                       # date order: every edge points forward
        if v == skip or B[v] == math.inf:
            continue
        for (a, b), w in E.items():
            if a == v and b != skip:
                B[b] = min(B[b], max(B[a], w))
    return B


def backward(V, E, y):
    C = {v: math.inf for v in V}
    C[y] = 0.0
    for v in reversed(V):
        if C[v] == math.inf:
            continue
        for (a, b), w in E.items():
            if b == v:
                C[a] = min(C[a], max(C[b], w))
    return C


def classify(M, A, eps):
    if M <= eps < A:
        return 'compulsory'
    if M <= eps and A <= eps:
        return 'optional'
    if A <= eps < M:
        return 'absent'
    return 'unreachable'


def thresholds(lines, T, L, f, y, eps):
    """Through- and bypass thresholds of every interior vertex, by Proposition 2 and by deletion."""
    V, E = graph(lines, T, L)
    B = forward(V, E, f)
    C = backward(V, E, y)
    Mz = {v: max(B[v], C[v]) for v in V}
    rows = []
    for z in V:
        if not f[0] < z[0] < y[0]:
            continue
        same = min((Mz[w] for w in V if w[0] == z[0] and w != z), default=math.inf)
        jump = min((max(B[a], wt, C[b]) for (a, b), wt in E.items() if a[0] < z[0] < b[0]), default=math.inf)
        A_formula = min(same, jump)
        A_delete = forward(V, E, f, skip=z)[y]
        assert (A_formula == A_delete) or abs(A_formula - A_delete) < 1e-9, (z, A_formula, A_delete)
        assert abs(min(Mz[z], A_formula) - B[y]) < 1e-9 or (B[y] == math.inf)
        rows.append({'date': z[0], 'rank': z[1], 'M': Mz[z], 'A': A_formula, 'A_by_deletion': A_delete,
                     'class': classify(Mz[z], A_formula, eps)})
    return {'B_f': B, 'B_y': C, 'B_fy': B[y], 'rows': rows, 'edges': E, 'vertices': V}


def route(lines, T, L, f, y):
    """One attaining route of least cost (minimising predecessor, ties to the latest, then lowest rank)."""
    V, E = graph(lines, T, L)
    B = forward(V, E, f)
    path = [y]
    while path[-1] != f:
        b = path[-1]
        cands = [(max(B[a], w), -a[0], a[1], a) for (a, bb), w in E.items() if bb == b and B[a] < math.inf]
        best = min(cands)
        assert abs(best[0] - B[b]) < 1e-12
        path.append(best[3])
    return path[::-1]


def matching(lines, T, p):
    """Adjacent overlap matching: pi_i maximises sum_k |u_{i,k}' u_{i+1,pi(k)}| over permutations."""
    perms = []
    for i in range(1, T):
        best, arg = -1.0, None
        for pi in itertools.permutations(range(1, p + 1)):
            s = sum(abs(float(lines[(i, k)] @ lines[(i + 1, pi[k - 1])])) for k in range(1, p + 1))
            if s > best + 1e-12:
                best, arg = s, pi
        perms.append(arg)
    return perms


def follow(perms, k0):
    chain, k = [k0], k0
    for pi in perms:
        k = pi[k - 1]
        chain.append(k)
    return chain
