"""mc_core.py -- shared pieces of the numerical experiment (Section 7; Supplement).

Populations, exact Wishart sampling, the Thompson pivot, adjacent matching on the two leading ranks, the bounds
from regions, and the vectorised bottleneck passes (the same recursion as replay/trailcore.py).  NumPy only.
Angles in degrees.  Dates are 0, ..., T-1; ranks 0 and 1 are the two leading ranks.  No turn limit appears.
"""
import math

import numpy as np

DEG = math.pi / 180
CAP = 2              # the visit cap
N_TRIALS = 128       # recordings per unit; K units pooled give m = 128 K recordings per date


# ------------------------------------------------------------------ populations
def spikes_exchange(T, period):
    """Variances of patterns a and b at dates 0..T-1: 6 +- 2 cos(2 pi (j + 1/2) / period).
    They exchange order between dates, never at a date."""
    j = np.arange(T)
    c = 2.0 * np.cos(2 * math.pi * (j + 0.5) / period)
    return 6.0 + c, 6.0 - c


def frame_angles(T, step_deg=5.0):
    return step_deg * np.arange(T)


def population(p, la, lb, theta_deg):
    """Sigma_j = R(theta_j) diag(la_j, lb_j, 1, ..., 1) R(theta_j)', rotation in the plane of the first two axes."""
    T = len(theta_deg)
    S = np.zeros((T, p, p))
    for j in range(T):
        c, s = math.cos(theta_deg[j] * DEG), math.sin(theta_deg[j] * DEG)
        R = np.eye(p)
        R[0, 0], R[0, 1], R[1, 0], R[1, 1] = c, -s, s, c
        S[j] = R @ np.diag([la[j], lb[j]] + [1.0] * (p - 2)) @ R.T
    return S


# ------------------------------------------------------------------ sampling
def bartlett(rng, size, p, m):
    """Lower-triangular A with A A' ~ Wishart_p(I, m), exactly, for integer m >= p."""
    A = np.tril(rng.standard_normal(size + (p, p)), -1)
    idx = np.arange(p)
    A[..., idx, idx] = np.sqrt(rng.chisquare(m - idx, size=size + (p,)))
    return A


def pivot_from_A(A, m):
    """Thompson distance between the sample second-moment matrix and its population: max |log eig(A A'/m)|."""
    w = np.linalg.eigvalsh(A @ np.swapaxes(A, -1, -2) / m)
    return np.max(np.abs(np.log(w)), axis=-1)


def sample_gaussian(rng, Sigma, R, m):
    """R replications of the T pooled second-moment matrices; returns (S_hat, pivot) with shapes (R,T,p,p), (R,T)."""
    T, p, _ = Sigma.shape
    L = np.linalg.cholesky(Sigma)
    A = bartlett(rng, (R, T), p, m)
    LA = L[None] @ A
    return LA @ np.swapaxes(LA, -1, -2) / m, pivot_from_A(A, m)


def sample_t5(rng, Sigma, R, m):
    """Recordings multivariate Student with 5 degrees of freedom, scaled to covariance Sigma; known zero mean."""
    T, p, _ = Sigma.shape
    L = np.linalg.cholesky(Sigma)
    S = np.empty((R, T, p, p))
    piv = np.empty((R, T))
    for r in range(R):
        for j in range(T):
            z = rng.standard_normal((m, p))
            g = rng.chisquare(5, size=m) / 3.0          # x = z / sqrt(chi2_5 / 3) has covariance I
            x = z / np.sqrt(g)[:, None]
            W = x.T @ x / m                              # second moment in whitened coordinates
            S[r, j] = L[j] @ W @ L[j].T
            piv[r, j] = np.max(np.abs(np.log(np.linalg.eigvalsh(W))))
    return S, piv


# ------------------------------------------------------------------ eigen-quantities of the two leading ranks
def leading(S):
    """Eigenvalues (descending, all) and the unit eigenvectors of ranks 0 and 1.  S: (..., p, p)."""
    w, V = np.linalg.eigh(S)
    w = w[..., ::-1]
    U = V[..., ::-1][..., :, :2]                         # (..., p, 2): columns are ranks 0 and 1
    return w, U


def turns_between(U1, U2):
    """Turn (degrees) between rank k of U1 and rank l of U2: (..., 2, 2)."""
    c = np.abs(np.swapaxes(U1, -1, -2) @ U2)
    return np.degrees(np.arccos(np.clip(c, 0.0, 1.0)))


def lag_turns(U):
    """U: (R, T, p, 2).  Returns the turns at lag 1, (R, T-1, 2, 2), and at lag 2, (R, T-2, 2, 2)."""
    return turns_between(U[:, :-1], U[:, 1:]), turns_between(U[:, :-2], U[:, 2:])


# ------------------------------------------------------------------ bottleneck passes on the two leading ranks
def forward_pass(t1, t2, founder_rank=0, banned=None):
    """Least route cost from (date 0, founder_rank) to every (date j, rank k), visit cap 2.
    t1: (R, T-1, 2, 2) costs of edges j -> j+1; t2: (R, T-2, 2, 2) costs of edges j -> j+2.
    banned: optional (date, rank) removed from the graph.  Returns B: (R, T, 2), inf where unreachable."""
    R, Tm1 = t1.shape[0], t1.shape[1]
    T = Tm1 + 1
    B = np.full((R, T, 2), np.inf)
    B[:, 0, founder_rank] = 0.0
    if banned is not None and banned[0] == 0:
        raise ValueError
    for j in range(1, T):
        cand = np.maximum(B[:, j - 1, :, None], t1[:, j - 1])            # (R, from, to)
        best = cand.min(axis=1)
        if j >= 2:
            cand2 = np.maximum(B[:, j - 2, :, None], t2[:, j - 2])
            best = np.minimum(best, cand2.min(axis=1))
        B[:, j] = best
        if banned is not None and banned[0] == j:
            B[:, j, banned[1]] = np.inf
    return B


def backward_pass(t1, t2, target_rank=0):
    """Least route cost from every (date j, rank k) to (date T-1, target_rank)."""
    R, Tm1 = t1.shape[0], t1.shape[1]
    T = Tm1 + 1
    C = np.full((R, T, 2), np.inf)
    C[:, T - 1, target_rank] = 0.0
    for j in range(T - 2, -1, -1):
        cand = np.maximum(t1[:, j], C[:, j + 1, None, :])                # (R, from, to)
        best = cand.min(axis=2)
        if j + 2 <= T - 1:
            cand2 = np.maximum(t2[:, j], C[:, j + 2, None, :])
            best = np.minimum(best, cand2.min(axis=2))
        C[:, j] = best
    return C


# ------------------------------------------------------------------ regions: group bound and edge bounds
def group_bounds(w, rho):
    """Per (.., date) and leading rank: resolved flag and the group bound in degrees.
    Rank 0 needs log(w0/w1) > 2 rho; rank 1 needs that and log(w1/w2) > 2 rho.  The bound is
    arcsin(sinh(rho/2) / sinh((l - rho)/2)), l the smaller log-gap; 90 when the ratio is at least 1."""
    l01 = np.log(w[..., 0] / w[..., 1])
    l12 = np.log(w[..., 1] / w[..., 2])
    ell = np.stack([l01, np.minimum(l01, l12)], axis=-1)
    resolved = ell > 2 * rho
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = math.sinh(rho / 2) / np.sinh(np.maximum(ell - rho, 1e-300) / 2)
    theta = np.degrees(np.arcsin(np.clip(ratio, 0.0, 1.0)))
    theta = np.where(resolved, theta, 90.0)
    return resolved, theta


def edge_bounds(turn, th_from, th_to, res_from, res_to):
    """Lower and upper bounds on the turns of the edges: turn -+ the two group bounds, clipped to [0, 90];
    [0, 90] when either end is unresolved.  turn: (R, n, 2, 2); th_*, res_*: (R, n, 2)."""
    width = th_from[..., :, None] + th_to[..., None, :]
    both = res_from[..., :, None] & res_to[..., None, :]
    ub = np.where(both, np.minimum(turn + width, 90.0), 90.0)
    lb = np.where(both, np.maximum(turn - width, 0.0), 0.0)
    return lb, ub


def region_bounds(w, U, rho):
    """Edge bounds at lags 1 and 2 for a batch: returns (lb1, ub1, lb2, ub2, resolved)."""
    res, th = group_bounds(w, rho)
    t1, t2 = lag_turns(U)
    lb1, ub1 = edge_bounds(t1, th[:, :-1], th[:, 1:], res[:, :-1], res[:, 1:])
    lb2, ub2 = edge_bounds(t2, th[:, :-2], th[:, 2:], res[:, :-2], res[:, 2:])
    return lb1, ub1, lb2, ub2, res


# ------------------------------------------------------------------ the other procedures
def matching_labels(U):
    """Adjacent matching on the two leading ranks by total absolute overlap; the rank that carries the founder
    (rank 0 of date 0) at every date.  Returns (R, T) integers in {0, 1}."""
    c = np.abs(np.swapaxes(U[:, :-1], -1, -2) @ U[:, 1:])                # (R, T-1, 2, 2)
    swap = (c[..., 0, 1] + c[..., 1, 0]) > (c[..., 0, 0] + c[..., 1, 1])
    lab = np.concatenate([np.zeros((U.shape[0], 1), dtype=int), np.cumsum(swap, axis=1) % 2], axis=1)
    return lab
