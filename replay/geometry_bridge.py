"""geometry_bridge.py -- numerical checks of the statements of Section 3 and Supplement S3 (the bridge).

G1.a  the path form of Theorem 1 on 3000 paths: concatenations of shortest segments, congruence flows, and
      rotations in the plane of two eigenvectors (on which the bound is attained);
G1.b  the sharpness example; G1.c the ball form; G1.f the two-point form;
G2    operator-norm balls inside Thompson and shape balls; G3 the inequalities among the three distances, the
      speed inequality and the Fisher information of centred Gaussians; G4 projectors and principal angles.
The check plan (families, counts, tolerances) was fixed before the script was written; where it left a sampling law
open, the choice is in the function's docstring. Checks marked ADDED were added afterwards and are reported apart.

Seed 20261202 for every generator, one generator per statement.  NumPy and SciPy only.
  python3 replay/geometry_bridge.py            write replay/geometry_bridge_out.json
  python3 replay/geometry_bridge.py --check    require it to equal what this script computes
"""
import json
import math
import os
import sys

import numpy as np
from scipy.linalg import expm

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261202


# ---------------------------------------------------------------- helpers
def sym(M):
    return (M + np.swapaxes(M, -1, -2)) / 2


def haar(rng, p):
    Q, R = np.linalg.qr(rng.normal(size=(p, p)))
    return Q * np.sign(np.diag(R))


def eig_desc(X):
    w, V = np.linalg.eigh(sym(X))
    return w[..., ::-1], V[..., ::-1]


def powm(X, a):
    w, V = np.linalg.eigh(sym(X))
    return (V * w ** a) @ V.T


def mus(A, B):
    """Eigenvalues of A^{-1} B, increasing."""
    Ai = powm(A, -0.5)
    return np.linalg.eigvalsh(sym(Ai @ B @ Ai))


def d_T(A, B):
    return float(np.max(np.abs(np.log(mus(A, B)))))


def d_H(A, B):
    m = mus(A, B)
    return float(0.5 * math.log(m[-1] / m[0]))


def d_AI(A, B):
    return float(np.sqrt(np.sum(np.log(mus(A, B)) ** 2)))


def block_gap_from_logs(lw, a, b):
    """Exterior log-gap of the block of ranks a..b (0-based, inclusive); lw decreasing, last axis."""
    p = lw.shape[-1]
    g = np.full(lw.shape[:-1], np.inf)
    if a > 0:
        g = np.minimum(g, lw[..., a - 1] - lw[..., a])
    if b < p - 1:
        g = np.minimum(g, lw[..., b] - lw[..., b + 1])
    return g


def block_gap(X, a, b):
    w, _ = eig_desc(X)
    return float(block_gap_from_logs(np.log(w), a, b))


def block_basis(X, a, b):
    _, V = eig_desc(X)
    return V[:, a:b + 1]


def theta_max(U, V):
    """Largest principal angle (radians) of the column spans of U and V (orthonormal, equal dimension)."""
    s = np.linalg.svd(V - U @ (U.T @ V), compute_uv=False)[0]
    c = np.linalg.svd(U.T @ V, compute_uv=False)[-1]
    return float(math.atan2(min(s, 1.0), max(c, 0.0)))


def draw_block(rng, p):
    size = int(rng.integers(1, min(3, p - 1) + 1))
    a = int(rng.integers(0, p - size + 1))
    return a, a + size - 1


def draw_spd(rng, p, a=None, b=None, tie=False):
    """Log-eigenvalues uniform on [-3, 3], Haar eigenvectors; with tie, two ranks inside the block made equal."""
    lw = np.sort(rng.uniform(-3, 3, size=p))[::-1].copy()
    if tie and a is not None and b > a:
        k = int(rng.integers(a, b))
        lw[k + 1] = lw[k]
    Q = haar(rng, p)
    return (Q * np.exp(lw)) @ Q.T, lw


# ---------------------------------------------------------------- G1.a
def g1a(rng):
    """Paths.  Sampling laws chosen here (the plan fixes the families, counts, p, blocks, grid and tolerances):
    segments: A_{i+1} = A_i^{1/2} exp(s H) A_i^{1/2}, H symmetric Gaussian scaled to operator norm 1, and
      s = u * g0 with u uniform on (0.05, 0.6) and g0 the exterior gap of the block at the start of the path;
    flows: K Gaussian scaled to operator norm u * min(1, g0), u uniform on (0.05, 1);
    rotations: by phi uniform on (0, pi/2] in the plane of two eigenvectors, one in the block and one outside,
      adjacent to it with probability 1/2 and any outside rank otherwise.
    A tie inside the block is imposed with probability 1/3 when the block has at least two ranks."""
    out = {"segments": [], "flows": [], "rotations": []}
    redraws = {"segments": 0, "flows": 0, "rotations": 0}
    ties = 0
    NG = 2001

    def record(kind, p, a, b, ang, r, g, tied, tol):
        bound = r / (2 * math.sinh(g / 2))
        out[kind].append({"p": p, "size": b - a + 1, "pos": "end" if (a == 0 or b == p - 1) else "inside",
                          "tied": tied, "ratio": ang / bound, "violation": bool(ang > bound * (1 + tol)),
                          "g": g})

    # 1500 concatenations of 3 to 5 shortest segments
    while len(out["segments"]) < 1500:
        p = int(rng.integers(3, 9))
        a, b = draw_block(rng, p)
        tied = bool(rng.random() < 1 / 3 and b > a)
        A, lw = draw_spd(rng, p, a, b, tied)
        g0 = float(block_gap_from_logs(lw, a, b))
        m = int(rng.integers(3, 6))
        pts = [A]
        for _ in range(m):
            H = sym(rng.normal(size=(p, p)))
            H /= np.linalg.norm(H, 2)
            s = rng.uniform(0.05, 0.6) * g0
            R = powm(pts[-1], 0.5)
            wH, VH = np.linalg.eigh(H)
            pts.append(sym(R @ ((VH * np.exp(s * wH)) @ VH.T) @ R))
        r = sum(d_H(pts[i], pts[i + 1]) for i in range(m))
        # least exterior gap on a grid of 2001 points over the whole path
        ts = np.linspace(0, m, NG)
        gmin = np.inf
        for i in range(m):
            sel = ts[(ts >= i) & (ts <= i + 1)] - i
            R = powm(pts[i], 0.5)
            Ri = powm(pts[i], -0.5)
            wM, VM = np.linalg.eigh(sym(Ri @ pts[i + 1] @ Ri))
            G = R @ ((VM[None, :, :] * (wM[None, :] ** sel[:, None])[:, None, :]) @ VM.T) @ R
            lws = np.log(np.linalg.eigvalsh(sym(G))[:, ::-1])
            gmin = min(gmin, float(block_gap_from_logs(lws, a, b).min()))
        if gmin < 0.02:
            redraws["segments"] += 1
            continue
        ties += tied
        ang = theta_max(block_basis(pts[0], a, b), block_basis(pts[-1], a, b))
        record("segments", p, a, b, ang, r, gmin, tied, 1e-6)

    # 1000 congruence flows exp(tK) A exp(tK)'
    while len(out["flows"]) < 1000:
        p = int(rng.integers(3, 9))
        a, b = draw_block(rng, p)
        tied = bool(rng.random() < 1 / 3 and b > a)
        A, lw = draw_spd(rng, p, a, b, tied)
        g0 = float(block_gap_from_logs(lw, a, b))
        K = rng.normal(size=(p, p))
        K *= rng.uniform(0.05, 1.0) * min(1.0, g0) / np.linalg.norm(K, 2)
        tg = np.linspace(0, 1, NG)
        E = expm(tg[:, None, None] * K[None])
        X = E @ A @ np.swapaxes(E, 1, 2)
        lws = np.log(np.linalg.eigvalsh(sym(X))[:, ::-1])
        gmin = float(block_gap_from_logs(lws, a, b).min())
        if gmin < 0.02:
            redraws["flows"] += 1
            continue
        tm = (np.arange(2000) + 0.5) / 2000
        E = expm(tm[:, None, None] * K[None])
        Xm = sym(E @ A @ np.swapaxes(E, 1, 2))
        Xd = K @ Xm + Xm @ K.T
        w, V = np.linalg.eigh(Xm)
        Xih = (V * (w ** -0.5)[:, None, :]) @ np.swapaxes(V, 1, 2)
        ww = np.linalg.eigvalsh(sym(Xih @ Xd @ Xih))
        r = float(np.mean((ww[:, -1] - ww[:, 0]) / 2))
        ties += tied
        ang = theta_max(block_basis(X[0], a, b), block_basis(X[-1], a, b))
        record("flows", p, a, b, ang, r, gmin, tied, 2e-3)

    # 500 planar rotations embedded in p dimensions (exact length 2 phi sinh(h/2), h the log-gap of the two ranks)
    while len(out["rotations"]) < 500:
        p = int(rng.integers(3, 9))
        a, b = draw_block(rng, p)
        tied = bool(rng.random() < 1 / 3 and b > a)
        A, lw = draw_spd(rng, p, a, b, tied)
        g0 = float(block_gap_from_logs(lw, a, b))
        if g0 < 0.02:
            redraws["rotations"] += 1
            continue
        outside = [j for j in range(p) if j < a or j > b]
        if rng.random() < 0.5:
            cand = [(a, a - 1)] if a > 0 else []
            cand += [(b, b + 1)] if b < p - 1 else []
            k, j = cand[int(rng.integers(len(cand)))]
        else:
            k, j = int(rng.integers(a, b + 1)), outside[int(rng.integers(len(outside)))]
        phi = math.pi / 2 * (1 - rng.random())
        _, V = eig_desc(A)
        h = abs(lw[k] - lw[j])
        Rm = np.eye(p)
        c, s = math.cos(phi), math.sin(phi)
        Rm[k, k], Rm[k, j], Rm[j, k], Rm[j, j] = c, -s, s, c
        Rot = V @ Rm @ V.T
        r = 2 * phi * math.sinh(h / 2)
        ties += tied
        # the end's block eigenspace is the rotated one (the eigenvalues do not move along the path)
        ang = theta_max(V[:, a:b + 1], Rot @ V[:, a:b + 1])
        record("rotations", p, a, b, ang, r, g0, tied, 1e-6)

    res = {"redraws": redraws, "cases_with_a_tie_inside_the_block": int(ties)}
    for kind, rows in out.items():
        res[kind] = {
            "n": len(rows),
            "violations": int(sum(x["violation"] for x in rows)),
            "largest_ratio": max(x["ratio"] for x in rows),
            "largest_ratio_by_block_size": {str(k): max([x["ratio"] for x in rows if x["size"] == k], default=None)
                                            for k in (1, 2, 3)},
            "largest_ratio_inside_blocks": max([x["ratio"] for x in rows if x["pos"] == "inside"], default=None),
            "largest_ratio_tied": max([x["ratio"] for x in rows if x["tied"]], default=None),
            "n_inside": int(sum(x["pos"] == "inside" for x in rows)),
            "least_g": min(x["g"] for x in rows),
        }
    return res


# ---------------------------------------------------------------- G1.b
def g1b(rng):
    worst_len, worst_gap, worst_ang = 0.0, 0.0, 0.0
    worst_len_at = None
    N = 20000
    for _ in range(400):
        g = math.exp(rng.uniform(math.log(0.01), math.log(6)))
        phi = math.pi / 2 * (1 - rng.random())
        al, be = math.exp(g / 2), math.exp(-g / 2)
        th = np.linspace(0, phi, N + 1)
        c, s = np.cos(th), np.sin(th)
        X = np.empty((N + 1, 2, 2))
        X[:, 0, 0] = al * c * c + be * s * s
        X[:, 1, 1] = al * s * s + be * c * c
        X[:, 0, 1] = X[:, 1, 0] = (al - be) * c * s
        # shape distance of consecutive points from the eigenvalues of X_i^{-1} X_{i+1}
        M = np.linalg.solve(X[:-1], X[1:])
        tr = M[:, 0, 0] + M[:, 1, 1]
        det = M[:, 0, 0] * M[:, 1, 1] - M[:, 0, 1] * M[:, 1, 0]
        disc = np.sqrt(np.maximum((M[:, 0, 0] - M[:, 1, 1]) ** 2 + 4 * M[:, 0, 1] * M[:, 1, 0], 0))
        dh = 0.5 * np.log((tr + disc) / (tr - disc))
        length = float(dh.sum())
        exact = 2 * phi * math.sinh(g / 2)
        rel = abs(length - exact) / exact
        if rel > worst_len:
            worst_len, worst_len_at = rel, {"g": g, "phi": phi}
        w = np.linalg.eigvalsh(X)
        worst_gap = max(worst_gap, float(np.max(np.abs(np.log(w[:, 1] / w[:, 0]) - g))))
        _, V = np.linalg.eigh(X[-1])
        u = V[:, 1]
        ang = math.atan2(abs(u[1]), abs(u[0]))
        worst_ang = max(worst_ang, abs(ang - phi))
    return {"n": 400, "largest_relative_error_of_length": worst_len, "at": worst_len_at,
            "largest_gap_deviation": worst_gap, "largest_angle_deviation": worst_ang,
            "pass_length_1e-6": bool(worst_len <= 1e-6), "pass_gap_1e-10": bool(worst_gap <= 1e-10),
            "pass_angle_1e-10": bool(worst_ang <= 1e-10)}


# ---------------------------------------------------------------- G1.c
def g1c(rng):
    """S: log-eigenvalues uniform on [-3, 3], redrawn until the block's exterior gap exceeds 2 rho + 0.01.
    M: Haar eigenvectors; log-eigenvalues uniform on [-rho, rho], and in half of the draws the two extreme ones set
    to rho and -rho, so that d_H(S, Sigma) = rho exactly."""
    n, viol, gapviol, worst = 0, 0, 0, 0.0
    worst_by = {"1": 0.0, "2": 0.0, "3": 0.0}
    while n < 3000:
        p = int(rng.integers(3, 9))
        a, b = draw_block(rng, p)
        rho = math.exp(rng.uniform(math.log(0.005), math.log(0.8)))
        S, lw = draw_spd(rng, p)
        gS = float(block_gap_from_logs(lw, a, b))
        if gS <= 2 * rho + 0.01:
            continue
        x = rng.uniform(-rho, rho, size=p)
        if n % 2 == 0:
            x[0], x[1] = rho, -rho
        Q = haar(rng, p)
        M = (Q * np.exp(x)) @ Q.T
        R = powm(S, 0.5)
        c = math.exp(rng.uniform(-3, 3))
        Sig = sym(c * R @ M @ R)
        dh = d_H(S, Sig)
        assert dh <= rho * (1 + 1e-9)
        gSig = block_gap(Sig, a, b)
        gapviol += gSig < gS - 2 * rho - 1e-9
        sn = math.sin(theta_max(block_basis(S, a, b), block_basis(Sig, a, b)))
        bound = math.sinh(rho / 2) / math.sinh((gS - rho) / 2)
        viol += sn > bound + 1e-9
        worst = max(worst, sn / bound)
        worst_by[str(b - a + 1)] = max(worst_by[str(b - a + 1)], sn / bound)
        n += 1
    # ADDED: the planar extreme.  S = diag(e^{g/2}, e^{-g/2}) (+) I-scaled rest; M = R(a) diag(e^rho, e^-rho) R(a)'
    # scanned over a; the largest sine of the turn against the bound and against the exact cone of Theorem S3.
    added = {"n": 0, "violations": 0, "largest_ratio_to_bound": 0.0, "largest_gap_to_cone": 0.0}
    for _ in range(300):
        rho = math.exp(rng.uniform(math.log(0.005), math.log(0.8)))
        g = 2 * rho + math.exp(rng.uniform(math.log(0.01), math.log(4)))
        S = np.diag([math.exp(g / 2), math.exp(-g / 2)])
        best = 0.0
        for al in np.linspace(0, math.pi, 4001):
            c, s = math.cos(al), math.sin(al)
            Rm = np.array([[c, -s], [s, c]])
            M = Rm @ np.diag([math.exp(rho), math.exp(-rho)]) @ Rm.T
            Sig = np.diag(np.sqrt(np.diag(S))) @ M @ np.diag(np.sqrt(np.diag(S)))
            _, V = np.linalg.eigh(Sig)
            best = max(best, math.atan2(abs(V[1, 1]), abs(V[0, 1])))
        cone = 0.5 * math.asin(min(1.0, math.sinh(rho) / math.sinh(g / 2)))
        bound = math.sinh(rho / 2) / math.sinh((g - rho) / 2)
        added["n"] += 1
        added["violations"] += math.sin(best) > bound + 1e-9
        added["largest_ratio_to_bound"] = max(added["largest_ratio_to_bound"], math.sin(best) / bound)
        added["largest_gap_to_cone"] = max(added["largest_gap_to_cone"], abs(best - cone))
    return {"n": n, "violations": int(viol), "gap_violations": int(gapviol), "largest_ratio": worst,
            "largest_ratio_by_block_size": worst_by, "ADDED_planar_extreme": added}


# ---------------------------------------------------------------- G1.f
def g1f(rng):
    """A as in G1.a without ties; B = c A^{1/2} exp(s H) A^{1/2}, H symmetric Gaussian of operator norm 1,
    s = u * g0 with u uniform on (0.02, 0.9), c log-uniform on [e^-3, e^3]; redrawn unless every margin of the
    block is positive."""
    n, viol, worst, redraw = 0, 0, 0.0, 0
    worst_by = {"1": 0.0, "2": 0.0, "3": 0.0}
    least_margin = np.inf
    while n < 3000:
        p = int(rng.integers(3, 9))
        a, b = draw_block(rng, p)
        A, lw = draw_spd(rng, p)
        g0 = float(block_gap_from_logs(lw, a, b))
        H = sym(rng.normal(size=(p, p)))
        H /= np.linalg.norm(H, 2)
        s = rng.uniform(0.02, 0.9) * g0
        R = powm(A, 0.5)
        wH, VH = np.linalg.eigh(H)
        B = sym(math.exp(rng.uniform(-3, 3)) * R @ ((VH * np.exp(s * wH)) @ VH.T) @ R)
        dh = d_H(A, B)
        lA = np.log(eig_desc(A)[0])
        lB = np.log(eig_desc(B)[0])
        ms = []
        if a > 0:
            ms.append(((lA[a - 1] - lA[a]) + (lB[a - 1] - lB[a])) / 2 - dh)
        if b < p - 1:
            ms.append(((lA[b] - lA[b + 1]) + (lB[b] - lB[b + 1])) / 2 - dh)
        m = min(ms)
        if m <= 1e-3:
            redraw += 1
            continue
        ang = theta_max(block_basis(A, a, b), block_basis(B, a, b))
        bound = dh / (2 * math.sinh(m / 2))
        viol += ang > bound + 1e-9
        worst = max(worst, ang / bound)
        worst_by[str(b - a + 1)] = max(worst_by[str(b - a + 1)], ang / bound)
        least_margin = min(least_margin, m)
        n += 1
    return {"n": n, "violations": int(viol), "largest_ratio": worst, "largest_ratio_by_block_size": worst_by,
            "redraws": redraw, "least_margin": float(least_margin)}


# ---------------------------------------------------------------- G2
def g2(rng):
    """S as in G1.a without ties, p in 3..8; E symmetric Gaussian scaled to operator norm 1."""
    viol_a = viol_b = notpd = 0
    worst_a = worst_b = 0.0
    wit_a = wit_b = 0.0
    for _ in range(2000):
        p = int(rng.integers(3, 9))
        S, lw = draw_spd(rng, p)
        lmin = math.exp(lw[-1])
        E = sym(rng.normal(size=(p, p)))
        E /= np.linalg.norm(E, 2)
        r = rng.uniform(0, 0.98) * lmin
        Sig = S + r * E
        notpd += np.linalg.eigvalsh(Sig)[0] <= 0
        ba = -math.log(1 - r / lmin)
        bb = math.atanh(r / lmin)
        dt, dh = d_T(S, Sig), d_H(S, Sig)
        viol_a += dt > ba + 1e-9
        viol_b += dh > bb + 1e-9
        worst_a, worst_b = max(worst_a, dt / ba), max(worst_b, dh / bb)
        # witness of G2.a
        _, V = eig_desc(S)
        v = V[:, -1]
        wit_a = max(wit_a, abs(d_T(S, S - r * np.outer(v, v)) - ba) / ba)
        # witness of G2.b: smallest eigenvalue doubled
        lw2 = lw.copy()
        lw2[-2] = lw2[-1]
        Q = haar(rng, p)
        S2 = (Q * np.exp(lw2)) @ Q.T
        S2 = sym(S2)
        Sig2 = S2 + r * (np.outer(Q[:, -1], Q[:, -1]) - np.outer(Q[:, -2], Q[:, -2]))
        wit_b = max(wit_b, abs(d_H(S2, Sig2) - bb) / bb)
    return {"n": 2000, "not_positive_definite": int(notpd), "violations_G2a": int(viol_a),
            "violations_G2b": int(viol_b), "largest_ratio_G2a": worst_a, "largest_ratio_G2b": worst_b,
            "witness_G2a_largest_relative_gap": wit_a, "witness_G2b_largest_relative_gap": wit_b,
            "pass_witnesses_1e-9": bool(wit_a <= 1e-9 and wit_b <= 1e-9)}


# ---------------------------------------------------------------- G3
def g3(rng):
    """Pairs: A, B independent draws of draw_spd, p in 2..8.  Equality cases built from prescribed log-eigenvalues
    of A^{-1}B.  Speeds: X a draw of draw_spd, X' symmetric Gaussian."""
    va = vb = vs = 0
    wl = wr = wb = wsp = 0.0
    eq = 0.0
    for i in range(4000):
        p = int(rng.integers(2, 9))
        A, _ = draw_spd(rng, p)
        B, _ = draw_spd(rng, p)
        dt, dh, dai = d_T(A, B), d_H(A, B), d_AI(A, B)
        va += (dt > dai + 1e-9) or (dai > math.sqrt(p) * dt + 1e-9)
        vb += dh > dai / math.sqrt(2) + 1e-9
        wl, wr = max(wl, dt / dai), max(wr, dai / (math.sqrt(p) * dt))
        wb = max(wb, dh / (dai / math.sqrt(2)))
        # equality cases
        R = powm(A, 0.5)
        Q = haar(rng, p)
        t = rng.uniform(0.1, 2)
        for kind in range(3):
            x = np.zeros(p)
            if kind == 0:
                x[0] = t                                        # one eigenvalue different from 1: d_T = d_AI
            elif kind == 1:
                x[:] = t * rng.choice([-1.0, 1.0], size=p)      # all |log mu| equal: d_AI = sqrt(p) d_T
            else:
                x[0], x[-1] = t, -t                             # (t, 0, ..., 0, -t): d_H = d_AI / sqrt 2
            Bq = sym(R @ ((Q * np.exp(x)) @ Q.T) @ R)
            dt, dh, dai = d_T(A, Bq), d_H(A, Bq), d_AI(A, Bq)
            e = [abs(dt - dai), abs(dai - math.sqrt(p) * dt), abs(dh - dai / math.sqrt(2))][kind]
            eq = max(eq, e)
        # pointwise speeds
        X, _ = draw_spd(rng, p)
        Xd = sym(rng.normal(size=(p, p)))
        Xi = powm(X, -0.5)
        w = np.linalg.eigvalsh(sym(Xi @ Xd @ Xi))
        sh, ai = (w[-1] - w[0]) / 2, math.sqrt(float(np.sum(w ** 2)))
        vs += sh > ai / math.sqrt(2) + 1e-9
        wsp = max(wsp, sh / (ai / math.sqrt(2)))
    # G3.c: variance of the score of N(0, Sigma) in the direction V
    fisher = []
    for _ in range(5):
        p = int(rng.integers(2, 6))
        Sg, _ = draw_spd(rng, p)
        V = sym(rng.normal(size=(p, p)))
        Si = np.linalg.inv(Sg)
        formula = 0.5 * float(np.trace(Si @ V @ Si @ V))
        Sih = powm(Sg, -0.5)
        bq = np.linalg.eigvalsh(sym(Sih @ V @ Sih))
        exact = 0.5 * float(np.sum(bq ** 2))
        L = np.linalg.cholesky(Sg)
        x = rng.normal(size=(10 ** 6, p)) @ L.T
        Bm = Si @ V @ Si
        score = 0.5 * np.einsum("ni,ij,nj->n", x, Bm, x) - 0.5 * float(np.trace(Si @ V))
        var = float(score.var())
        se = math.sqrt(float(((score - score.mean()) ** 4).mean() - var ** 2) / len(score))
        fisher.append({"p": p, "formula": formula, "exact_from_eigenvalues": exact,
                       "abs_gap_exact": abs(exact - formula), "simulated_variance": var, "standard_error": se,
                       "z": (var - formula) / se, "mean_of_score": float(score.mean())})
    return {"n": 4000, "violations_G3a": int(va), "violations_G3b": int(vb), "violations_speed": int(vs),
            "largest_dT_over_dAI": wl, "largest_dAI_over_sqrtp_dT": wr, "largest_dH_over_dAI_sqrt2": wb,
            "largest_speed_ratio": wsp, "equality_cases_largest_gap": eq, "pass_equality_1e-12": bool(eq <= 1e-12),
            "fisher": fisher,
            "pass_fisher": bool(all(abs(f["z"]) <= 4 and f["abs_gap_exact"] <= 1e-10 for f in fisher))}


# ---------------------------------------------------------------- G4
def g4(rng):
    """Subspaces: column spans of Gaussian matrices (uniform on the Grassmannian); equal dimension k in
    1..min(4, p-1), p in 3..8.  Different dimensions: k != l, both in 1..p-1."""
    e_op = e_fr = e_line = 0.0
    for _ in range(4000):
        p = int(rng.integers(3, 9))
        k = int(rng.integers(1, min(4, p - 1) + 1))
        U = np.linalg.qr(rng.normal(size=(p, k)))[0]
        V = np.linalg.qr(rng.normal(size=(p, k)))[0]
        P, Q = U @ U.T, V @ V.T
        sines = np.linalg.svd(V - U @ (U.T @ V), compute_uv=False)
        e_op = max(e_op, abs(np.linalg.norm(P - Q, 2) - sines[0]))
        e_fr = max(e_fr, abs(np.linalg.norm(P - Q, "fro") - math.sqrt(2 * float(np.sum(sines ** 2)))))
        if k == 1:
            turn = math.acos(min(1.0, abs(float(U[:, 0] @ V[:, 0]))))
            e_line = max(e_line, abs(np.linalg.norm(P - Q, 2) - math.sin(turn)),
                         abs(np.linalg.norm(P - Q, "fro") - math.sqrt(2) * math.sin(turn)))
    e_diff = 0.0
    for _ in range(1000):
        p = int(rng.integers(3, 9))
        k = int(rng.integers(1, p))
        l = int(rng.integers(1, p))
        while l == k:
            l = int(rng.integers(1, p))
        U = np.linalg.qr(rng.normal(size=(p, k)))[0]
        V = np.linalg.qr(rng.normal(size=(p, l)))[0]
        e_diff = max(e_diff, abs(np.linalg.norm(U @ U.T - V @ V.T, 2) - 1))
    return {"n_equal": 4000, "n_different": 1000, "largest_gap_operator_norm": e_op,
            "largest_gap_frobenius": e_fr, "largest_gap_lines": e_line, "largest_gap_different_dimensions": e_diff,
            "pass_1e-10": bool(max(e_op, e_fr, e_line, e_diff) <= 1e-10)}


def run():
    res = {"script": "geometry_bridge.py", "seed": SEED, "numpy": np.__version__}
    for name, f in (("G1.a", g1a), ("G1.b", g1b), ("G1.c", g1c), ("G1.f", g1f), ("G2", g2), ("G3", g3),
                    ("G4", g4)):
        res[name] = f(np.random.default_rng(SEED))
    return res


def rounded(o):
    """Results rounded to 12 significant digits, so that --check compares across platforms' last bits."""
    if isinstance(o, float):
        return float(f"{o:.12g}")
    if isinstance(o, dict):
        return {k: rounded(v) for k, v in o.items()}
    if isinstance(o, list):
        return [rounded(v) for v in o]
    return o


if __name__ == "__main__":
    res = rounded(run())
    path = os.path.join(HERE, "geometry_bridge_out.json")
    if "--check" in sys.argv:
        with open(path) as fh:
            old = json.load(fh)
        old.pop("numpy", None)
        res.pop("numpy", None)
        if old != res:
            sys.exit("geometry_bridge_out.json differs from what this script computes")
        print("geometry_bridge_out.json reproduced")
    else:
        with open(path, "w") as fh:
            json.dump(res, fh, indent=1)
        print(json.dumps(res, indent=1))
