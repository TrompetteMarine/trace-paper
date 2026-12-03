"""proposition_checks.py -- random checks of the propositions of the paper (Supplement S2.7).

Independent of the other replay scripts: every graph computation here is written afresh. Python 3 with NumPy and
SciPy (SciPy for generalized eigenvalues, the incomplete beta function, quadrature and a bounded minimiser).
Checks, on random instances with fixed seeds: the reflection after a date (Proposition 4); classes under bounds
(Proposition 5); route length and least length; the tie margin, the tie path and the turn bound (Supplement S2.5);
the chance probability of a small turn (Supplement S2.6); and the tie margins of the crossing. Writes
replay/proposition_checks_out.json. Run from the archive's top folder: python3 replay/proposition_checks.py (a few minutes).
"""
import itertools
import json
import math
import os
import re
import sys

import numpy as np
from scipy import integrate, linalg, optimize, special

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = {}
INF = math.inf


def rand_orth(rng, p):
    q, r = np.linalg.qr(rng.standard_normal((p, p)))
    return q * np.sign(np.diag(r))


# ------------------------------------------------------------------- reflection after a date (Proposition 4)
def spectral_vertices(S, tol=1e-9):
    """Vertices of one matrix: simple eigenvalues as lines, maximal runs of equal eigenvalues as blocks.
    Returns a list of (rank_block, basis) with rank blocks as (a, b) one-based inclusive."""
    w, V = np.linalg.eigh(S)
    order = np.argsort(w)[::-1]
    w, V = w[order], V[:, order]
    out, a = [], 0
    p = len(w)
    while a < p:
        b = a
        while b + 1 < p and abs(w[b + 1] - w[a]) <= tol * max(1.0, abs(w[0])):
            b += 1
        out.append(((a + 1, b + 1), V[:, a:b + 1]))
        a = b + 1
    return w, out


def cos_turn(Qa, Qb):
    """Cosine of the turn: lines and equal blocks, the smallest principal cosine; a line and a block, the
    norm of the projection of the line onto the block (containment)."""
    if Qa.shape[1] == Qb.shape[1]:
        return float(np.linalg.svd(Qa.T @ Qb, compute_uv=False).min())
    small, big = (Qa, Qb) if Qa.shape[1] < Qb.shape[1] else (Qb, Qa)
    return float(np.linalg.svd(big.T @ small, compute_uv=False).min())


def check_p31(n=2000, seed=20261130):
    rng = np.random.default_rng(seed)
    worst_kept, worst_eig, changed, blocks_used = 0.0, 0.0, 0, 0
    match_same, match_tested, l1_same, l1_tested = 0, 0, 0, 0
    for it in range(n):
        T, p = int(rng.integers(3, 9)), int(rng.integers(2, 7))
        k = int(rng.integers(1, T))                     # 1 <= k < T (one-based)
        rep = rng.random() < 0.25 and p >= 2
        S = []
        for j in range(1, T + 1):
            lam = np.sort(rng.uniform(0.2, 10.0, p))[::-1]
            if rep and j == k:
                i0 = int(rng.integers(0, p - 1))
                lam[i0 + 1] = lam[i0]
            O = rand_orth(rng, p)
            S.append(O @ np.diag(lam) @ O.T)
        S = [(M + M.T) / 2 for M in S]
        # an arbitrary orthonormal eigenbasis of Sigma_k (rotated inside a repeated eigenspace)
        wk, Vk = np.linalg.eigh(S[k - 1])
        if rep:
            blocks_used += 1
            for a in range(p - 1):
                if abs(wk[a] - wk[a + 1]) < 1e-9 * max(1, abs(wk[-1])):
                    th = rng.uniform(0, 2 * math.pi)
                    R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
                    Vk[:, a:a + 2] = Vk[:, a:a + 2] @ R
        s = rng.choice([-1.0, 1.0], size=p)
        D = Vk @ np.diag(s) @ Vk.T
        S2 = [M if j <= k else (D @ M @ D.T) for j, M in enumerate(S, start=1)]
        S2 = [(M + M.T) / 2 for M in S2]
        V1 = [spectral_vertices(M) for M in S]
        V2 = [spectral_vertices(M) for M in S2]
        for (w1, v1), (w2, v2) in zip(V1, V2):
            worst_eig = max(worst_eig, float(np.max(np.abs(w1 - w2))) / max(1.0, float(np.max(np.abs(w1)))))
            assert [r for r, _ in v1] == [r for r, _ in v2], 'vertex sets differ'
        moved = 0.0
        for i in range(1, T + 1):
            for j in range(i + 1, T + 1):
                for (ra, Qa), (ra2, Qa2) in zip(V1[i - 1][1], V2[i - 1][1]):
                    for (rb, Qb), (rb2, Qb2) in zip(V1[j - 1][1], V2[j - 1][1]):
                        c1, c2 = cos_turn(Qa, Qb), cos_turn(Qa2, Qb2)
                        if i < k < j:
                            moved = max(moved, abs(math.degrees(math.acos(min(1, c1))) -
                                                   math.degrees(math.acos(min(1, c2)))))
                        else:
                            worst_kept = max(worst_kept, abs(c1 - c2))
        changed += moved > 1.0
        # (c) adjacent matching (simple spectra, p <= 5) and the visit-cap-one thresholds
        if not rep and p <= 5:
            match_tested += 1
            def perms(VV):
                out = []
                for i in range(T - 1):
                    A_, B_ = VV[i][1], VV[i + 1][1]
                    best, arg = -1, None
                    for pi in itertools.permutations(range(p)):
                        sc = sum(abs(float(A_[a][1][:, 0] @ B_[pi[a]][1][:, 0])) for a in range(p))
                        if sc > best + 1e-12:
                            best, arg = sc, pi
                    out.append(arg)
                return out
            match_same += perms(V1) == perms(V2)
        if not rep:
            l1_tested += 1
            f = (1, int(rng.integers(1, p + 1)))
            y = (T, int(rng.integers(1, p + 1)))
            r1 = thresholds_from_turns(turn_dict(V1, T, 1), T, p, f, y)
            r2 = thresholds_from_turns(turn_dict(V2, T, 1), T, p, f, y)
            eq = lambda a_, b_: a_ == b_ or abs(a_ - b_) < 1e-9
            l1_same += set(r1) == set(r2) and all(eq(r1[z][0], r2[z][0]) and eq(r1[z][1], r2[z][1]) for z in r1)
    OUT['reflection'] = {'instances': n, 'with_repeated_eigenvalue_at_k': blocks_used,
                   'max_abs_cos_change_on_pairs_not_spanning_k': worst_kept,
                   'max_rel_eigenvalue_change': worst_eig,
                   'instances_with_a_spanning_turn_changed_by_more_than_1deg': changed,
                   'matching_identical': [match_same, match_tested],
                   'visit_cap_one_thresholds_identical': [l1_same, l1_tested],
                   'verdict': 'holds' if worst_kept < 1e-10 and worst_eig < 1e-10 and match_same == match_tested
                   and l1_same == l1_tested and changed > 0 else 'FAILS'}


def turn_dict(VV, T, L):
    """Turns (degrees) between lines of simple spectra, keyed ((i, r), (j, q)) one-based."""
    E = {}
    for i in range(1, T + 1):
        for j in range(i + 1, min(T, i + L) + 1):
            for (ra, Qa) in VV[i - 1][1]:
                for (rb, Qb) in VV[j - 1][1]:
                    c = min(1.0, abs(float(Qa[:, 0] @ Qb[:, 0])))
                    E[((i, ra[0]), (j, rb[0]))] = math.degrees(math.acos(c))
    return E


# --------------------------------------------------------------------------- bottleneck machinery (fresh)
def _adj(E):
    out, inc = {}, {}
    for (a, b), w in E.items():
        out.setdefault(a, []).append((b, w))
        inc.setdefault(b, []).append((a, w))
    return out, inc


def fwd(Vs, E, f, skip=None, adj=None):
    out = (adj or _adj(E))[0]
    B = {v: INF for v in Vs}
    B[f] = 0.0
    for v in sorted(Vs):
        if v == skip or B[v] == INF:
            continue
        bv = B[v]
        for b, w in out.get(v, ()):
            if b != skip:
                c = bv if bv > w else w
                if c < B[b]:
                    B[b] = c
    return B


def bwd(Vs, E, y, adj=None):
    inc = (adj or _adj(E))[1]
    C = {v: INF for v in Vs}
    C[y] = 0.0
    for v in sorted(Vs, reverse=True):
        if C[v] == INF:
            continue
        cv = C[v]
        for a, w in inc.get(v, ()):
            c = cv if cv > w else w
            if c < C[a]:
                C[a] = c
    return C


def MA(Vs, E, f, y):
    """{z: (M_z, A_z)} for interior z, A_z by deletion (independent of the bypass formula)."""
    adj = _adj(E)
    B, C = fwd(Vs, E, f, adj=adj), bwd(Vs, E, y, adj=adj)
    out = {}
    for z in Vs:
        if f[0] < z[0] < y[0]:
            out[z] = (max(B[z], C[z]), fwd(Vs, E, f, skip=z, adj=adj)[y])
    return out, B[y]


def thresholds_from_turns(E, T, p, f, y):
    Vs = sorted({a for a, _ in E} | {b for _, b in E} | {f, y})
    return MA(Vs, E, f, y)[0]


def klass(M, A, eps):
    if M <= eps < A:
        return 'compulsory'
    if M <= eps and A <= eps:
        return 'optional'
    if A <= eps < M:
        return 'absent'
    return 'unreachable'


def verdicts(ML, MU, AL, AU, eps):
    """Certified and refuted classes from the brackets (Proposition 5)."""
    BL, BU = min(ML, AL), min(MU, AU)
    cert, ref = set(), set()
    if MU <= eps < AL:
        cert.add('compulsory')
    if MU <= eps and AU <= eps:
        cert.add('optional')
    if AU <= eps < ML:
        cert.add('absent')
    if BL > eps:
        cert.add('unreachable')
    if ML > eps or AU <= eps:
        ref.add('compulsory')
    if ML > eps or AL > eps:
        ref.add('optional')
    if AL > eps or MU <= eps:
        ref.add('absent')
    if BU <= eps:
        ref.add('unreachable')
    return cert, ref


# ------------------------------------------------------------------ classes under bounds (Proposition 5)
def rand_dag(rng):
    T = int(rng.integers(3, 8))
    L = int(rng.integers(1, 4))
    labs = [int(rng.integers(1, 4)) for _ in range(T)]
    Vs = [(t, r) for t in range(1, T + 1) for r in range(1, labs[t - 1] + 1)]
    pairs = [(a, b) for a in Vs for b in Vs if 1 <= b[0] - a[0] <= L and rng.random() < 0.7]
    f = (1, int(rng.integers(1, labs[0] + 1)))
    y = (T, int(rng.integers(1, labs[-1] + 1)))
    return T, L, Vs, pairs, f, y


def check_p33(n=2000, seed=20261131):
    rng = np.random.default_rng(seed)
    eps_list = [5, 10, 20, 30, 40, 50, 70]
    viol_bracket = viol_lip = viol_width = viol_verdict = 0
    certified = refuted = opened = checked_labels = 0
    for it in range(n):
        T, L, Vs, pairs, f, y = rand_dag(rng)
        if not pairs:
            continue
        lo, hi = {}, {}
        for e in pairs:
            a = float(rng.uniform(0, 60))
            if rng.random() < 0.3:
                a = float(round(a))
            wdt = 0.0 if rng.random() < 0.15 else float(rng.uniform(0, 20))
            lo[e], hi[e] = a, min(90.0, a + wdt)
        resL, BLy = MA(Vs, lo, f, y)
        resU, BUy = MA(Vs, hi, f, y)
        width = max(hi[e] - lo[e] for e in pairs)
        reals = [lo, hi] + [{e: float(rng.uniform(lo[e], hi[e])) if rng.random() < 0.8 else
                             (lo[e] if rng.random() < 0.5 else hi[e]) for e in pairs} for _ in range(30)]
        exact = [MA(Vs, th, f, y) for th in reals]
        for z in resL:
            checked_labels += 1
            ML, AL = resL[z]
            MU, AU = resU[z]
            for (rz, _), th in zip(exact, reals):
                M, A = rz[z]
                if not (ML - 1e-12 <= M <= MU + 1e-12 and AL - 1e-12 <= A <= AU + 1e-12):
                    viol_bracket += 1
            for (r1, _), t1 in zip(exact[:6], reals[:6]):
                for (r2, _), t2 in zip(exact[:6], reals[:6]):
                    d = max(abs(t1[e] - t2[e]) for e in pairs)
                    for a_, b_ in zip(r1[z], r2[z]):
                        if math.isfinite(a_) and math.isfinite(b_) and abs(a_ - b_) > d + 1e-12:
                            viol_lip += 1
                        if math.isfinite(a_) != math.isfinite(b_):
                            viol_lip += 1
            for a_, b_ in ((ML, MU), (AL, AU)):
                if math.isfinite(a_) and math.isfinite(b_) and b_ - a_ > width + 1e-12:
                    viol_width += 1
            for eps in eps_list:
                cert, ref = verdicts(ML, MU, AL, AU, eps)
                if len(cert) > 1:
                    viol_verdict += 1
                certified += len(cert)
                refuted += len(ref)
                opened += (len(cert) == 0)
                for (rz, _) in exact:
                    c = klass(rz[z][0], rz[z][1], eps)
                    if any(c != x for x in cert) or c in ref:
                        viol_verdict += 1
    OUT['bounds'] = {'graphs': n, 'interior_labels': checked_labels, 'turn_limits': eps_list,
                   'bracket_violations': viol_bracket, 'lipschitz_violations': viol_lip,
                   'width_violations': viol_width, 'verdict_violations': viol_verdict,
                   'certified_verdicts': certified, 'refuted_verdicts': refuted,
                   'label_limit_pairs_without_certified_class': opened,
                   'verdict': 'holds' if viol_bracket == viol_lip == viol_width == viol_verdict == 0 and certified > 0
                   else 'FAILS'}


# --------------------------------------------------------------------------------- route length (S2.2)
def check_p35(n=500, seed=20261135):
    rng = np.random.default_rng(seed)
    bad_ineq, bad_least = 0, 0
    for it in range(n):
        p = int(rng.integers(2, 6))
        T, L, Vs, pairs, f, y = rand_dag(rng)
        lines = {v: (lambda g: g / np.linalg.norm(g))(rng.standard_normal(p)) for v in Vs}
        turn = {e: math.degrees(math.acos(min(1.0, abs(float(lines[e[0]] @ lines[e[1]]))))) for e in pairs}
        out = {}
        for a, b in pairs:
            out.setdefault(a, []).append(b)
        routes = []
        stack = [(f, [f])]
        while stack:
            v, path = stack.pop()
            if v == y:
                routes.append(path)
                continue
            for b in out.get(v, []):
                stack.append((b, path + [b]))
        d = math.degrees(math.acos(min(1.0, abs(float(lines[f] @ lines[y])))))
        for path in routes:
            ts = [turn[(path[i], path[i + 1])] for i in range(len(path) - 1)]
            if not (d <= sum(ts) + 1e-9 and sum(ts) <= len(ts) * max(ts) + 1e-9):
                bad_ineq += 1
        for eps in (10, 30, 50, 90):
            brute = min((sum(turn[(pa[i], pa[i + 1])] for i in range(len(pa) - 1)) for pa in routes
                         if max(turn[(pa[i], pa[i + 1])] for i in range(len(pa) - 1)) <= eps), default=INF)
            dist = {v: INF for v in Vs}
            dist[f] = 0.0
            for v in sorted(Vs):
                if dist[v] == INF:
                    continue
                for b in out.get(v, []):
                    w = turn[(v, b)]
                    if w <= eps:
                        dist[b] = min(dist[b], dist[v] + w)
            if not ((brute == INF and dist[y] == INF) or abs(brute - dist[y]) < 1e-9):
                bad_least += 1
    OUT['length'] = {'graphs': n, 'inequality_violations': bad_ineq, 'least_length_mismatches': bad_least,
                   'verdict': 'holds' if bad_ineq == bad_least == 0 else 'FAILS'}


# ------------------------------------------------------------------------- between two dates (S2.5)
def rand_pd(rng, p, spread=2.0):
    O = rand_orth(rng, p)
    return O @ np.diag(np.exp(rng.uniform(-spread, spread, p))) @ O.T


def dH(A, B):
    mu = linalg.eigh(B, A, eigvals_only=True)
    return 0.5 * math.log(mu.max() / mu.min())


def ell(X, k):
    w = np.sort(np.linalg.eigvalsh(X))[::-1]
    return math.log(w[k - 1]) - math.log(w[k])


def geo(A, B):
    Ah = linalg.sqrtm(A).real
    Aih = np.linalg.inv(Ah)
    M = Aih @ B @ Aih
    M = (M + M.T) / 2
    w, V = np.linalg.eigh(M)

    def G(t):
        X = Ah @ (V @ np.diag(w ** t) @ V.T) @ Ah
        return (X + X.T) / 2
    return G


def line_k(X, k):
    w, V = np.linalg.eigh(X)
    order = np.argsort(w)[::-1]
    return V[:, order[k - 1]]


def check_p36(n=2000, npath=500, seed=20261132):
    rng = np.random.default_rng(seed)
    bad_a = bad_c = bad_mg = bad_d = bad_geo = 0
    worst_ratio_d = 0.0
    for it in range(n):
        p = int(rng.integers(2, 7))
        A, B = rand_pd(rng, p), rand_pd(rng, p)
        d = dH(A, B)
        for k in range(1, p):
            if abs(ell(A, k) - ell(B, k)) > 2 * d + 1e-9:
                bad_a += 1
        G = geo(A, B)
        for t in (0.25, 0.5, 0.75):
            if abs(dH(A, G(t)) - t * d) > 1e-8 * max(1, d):
                bad_geo += 1
        k = int(rng.integers(1, p))
        ts = np.linspace(0, 1, 401)
        gaps = [ell(G(t), k) for t in ts]
        i0 = int(np.argmin(gaps))
        lo_t, hi_t = ts[max(i0 - 1, 0)], ts[min(i0 + 1, 400)]
        r = optimize.minimize_scalar(lambda t: ell(G(t), k), bounds=(lo_t, hi_t), method='bounded',
                                     options={'xatol': 1e-12})
        ts_ = float(r.x) if r.fun < gaps[i0] else float(ts[i0])
        g = min(float(r.fun), gaps[i0])
        m = (ell(A, k) + ell(B, k)) / 2 - d
        if m > g + 1e-9:
            bad_mg += 1
        X = G(ts_)
        w, V = np.linalg.eigh(X)
        order = np.argsort(w)[::-1]
        w, V = w[order], V[:, order]
        w2 = w.copy()
        gm = math.sqrt(w[k - 1] * w[k])
        w2[k - 1] = w2[k] = gm
        Tm = V @ np.diag(w2) @ V.T
        length = dH(A, X) + 2 * dH(X, Tm) + dH(X, B)
        tie = abs(math.log(w2[k - 1]) - math.log(w2[k]))
        if length > d + g + 1e-8 or tie > 1e-12:
            bad_c += 1
        # (d) on the geodesic: rotation of the rank-k line against r / (2 sinh(g/2)), g the least gap to neighbours
        nb = []
        for t in ts:
            Xt = G(t)
            ww = np.sort(np.linalg.eigvalsh(Xt))[::-1]
            gk = math.log(ww[k - 1] / ww[k])
            if k >= 2:
                gk = min(gk, math.log(ww[k - 2] / ww[k - 1]))
            nb.append(gk)
        gmin = min(nb)
        if gmin > 1e-3:
            rot = 0.0
            u0 = line_k(G(0.0), k)
            for t in np.linspace(0, 1, 2001)[1:]:
                u1 = line_k(G(t), k)
                rot += math.acos(min(1.0, abs(float(u0 @ u1))))
                u0 = u1
            bound = d / (2 * math.sinh(gmin / 2))
            worst_ratio_d = max(worst_ratio_d, rot / bound if bound > 0 else 0)
            if rot > bound * (1 + 1e-6) + 1e-9:
                bad_d += 1
    # (b) and (d) on random polygonal geodesic paths
    bad_b = 0
    for it in range(npath):
        p = int(rng.integers(2, 6))
        pts = [rand_pd(rng, p) for _ in range(int(rng.integers(3, 6)))]
        A, B = pts[0], pts[-1]
        seglen = [dH(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]
        r = sum(seglen)
        k = int(rng.integers(1, p))
        s0 = 0.0
        for i in range(len(pts) - 1):
            G = geo(pts[i], pts[i + 1])
            for t in np.linspace(0, 1, 101):
                s = s0 + t * seglen[i]
                X = G(t)
                lb = max(ell(A, k) - 2 * s, ell(B, k) - 2 * (r - s))
                if ell(X, k) < lb - 1e-8:
                    bad_b += 1
            s0 += seglen[i]
    OUT['between'] = {'pairs': n, 'paths': npath, 'lipschitz_violations': bad_a, 'geodesic_length_violations': bad_geo,
                   'tie_path_violations': bad_c, 'm_above_g': bad_mg, 'path_bound_violations': bad_b,
                   'turn_bound_violations': bad_d, 'largest_rotation_over_bound': worst_ratio_d,
                   'verdict': 'holds' if bad_a == bad_geo == bad_c == bad_mg == bad_b == bad_d == 0 else 'FAILS'}


def crossing13():
    alpha = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 22, 36]
    a = [7.2, 7.0, 6.7, 6.3, 5.8, 5.3, 4.9, 4.3, 3.8, 3.3, 2.8, 2.4, 2.0]
    S = []
    for al, x in zip(alpha, a):
        t = math.radians(al)
        R = np.array([[math.cos(t), -math.sin(t), 0], [math.sin(t), math.cos(t), 0], [0, 0, 1.0]])
        M = R @ np.diag([x, 9.2 - x, 0.8]) @ R.T
        S.append((M + M.T) / 2)
    return S


def crossing_margins():
    S = crossing13()
    rows = []
    for i in range(12):
        A, B = S[i], S[i + 1]
        d = dH(A, B)
        G = geo(A, B)
        row = {'step': '%d->%d' % (i + 1, i + 2), 'dH': d}
        for k in (1, 2):
            ts = np.linspace(0, 1, 2001)
            gaps = [ell(G(t), k) for t in ts]
            i0 = int(np.argmin(gaps))
            r = optimize.minimize_scalar(lambda t: ell(G(t), k), bounds=(ts[max(i0 - 1, 0)], ts[min(i0 + 1, 2000)]),
                                         method='bounded', options={'xatol': 1e-13})
            g = min(float(r.fun), gaps[i0])
            m = (ell(A, k) + ell(B, k)) / 2 - d
            row['m%d' % k], row['g%d' % k] = m, g
        rows.append(row)
    m1 = [r['m1'] for r in rows]
    neg = [r['step'] for r in rows if r['m1'] <= 0]
    others = [r['m1'] for r in rows if r['step'] != '7->8']
    g78 = [r['g1'] for r in rows if r['step'] == '7->8'][0]
    OUT['crossing_margins'] = {'rows': rows, 'steps_with_m1_le_0': neg, 'min_m1_other_steps': min(others),
                              'g1_7to8': g78}


# ------------------------------------------------------------------------ chance agreement (S2.6)
def check_p37(seed=20261133):
    rng = np.random.default_rng(seed)
    out = {}
    for p in (2, 3, 5, 10):
        for eps in (10.0, 20.0):
            x = math.sin(math.radians(eps)) ** 2
            formula = float(special.betainc((p - 1) / 2, 0.5, x))
            c = 2 * math.gamma(p / 2) / (math.gamma((p - 1) / 2) * math.gamma(0.5))
            quad = integrate.quad(lambda th: c * math.sin(th) ** (p - 2), 0, math.radians(eps),
                                  epsabs=1e-15, epsrel=1e-12)[0]
            row = {'formula': formula, 'integral': quad}
            if p in (2, 3, 5):
                g = rng.standard_normal((10 ** 6, p))
                ang = np.degrees(np.arccos(np.minimum(1, np.abs(g[:, 0]) / np.linalg.norm(g, axis=1))))
                ph = float(np.mean(ang <= eps))
                se = math.sqrt(formula * (1 - formula) / 10 ** 6)
                row.update({'monte_carlo': ph, 'z': (ph - formula) / se})
            out['p=%d,eps=%g' % (p, eps)] = row
    tsd = 18.86
    out['p=10,eps=treasury_direct'] = float(special.betainc(4.5, 0.5, math.sin(math.radians(tsd)) ** 2))
    ok = all(abs(v['formula'] - v['integral']) < 1e-10 and abs(v.get('z', 0)) < 4 for k, v in out.items()
             if isinstance(v, dict))
    ok = ok and abs(out['p=3,eps=20']['formula'] - (1 - math.cos(math.radians(20)))) < 1e-12
    ok = ok and 1e-5 < out['p=10,eps=20']['formula'] < 3e-5 and out['p=10,eps=treasury_direct'] < 1e-4
    out['verdict'] = 'holds' if ok else 'FAILS'
    OUT['chance'] = out


if __name__ == '__main__':
    check_p37()
    check_p35()
    crossing_margins()
    check_p36()
    check_p31()
    check_p33()
    with open(os.path.join(HERE, 'proposition_checks_out.json'), 'w') as fh:
        json.dump(OUT, fh, indent=1, default=float)
    for k, v in OUT.items():
        print(k, v.get('verdict', '') if isinstance(v, dict) else v)
