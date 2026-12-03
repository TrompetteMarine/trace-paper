"""carried_checks.py -- numerical checks of the region results of Supplement S3 (proved there on paper).

  (a) group bound (Theorem S1): for S in the Thompson region of radius rho about Sigma-hat, the line of a rank whose
      log-gaps to its neighbours exceed 2 rho is within arcsin(sinh(rho/2) / sinh((l - rho)/2)) of the sample line;
      checked on random 4 x 4 matrices, half of the draws on the boundary of the region;
  (b) identified cone (Theorem S3): in the plane, with log-gap l > 2 rho, every member's leading line is within
      theta* = (1/2) arcsin(sinh rho / sinh(l/2)) of the sample's, and the extreme point of the proof attains it;
  (c) Gaussian pivot (Theorem S2): the Thompson distance between a sample covariance of Gaussian recordings and its
      population matrix has a law free of the population matrix (two-sample Kolmogorov-Smirnov statistic against
      its 0.001 critical value);
  (d) the seven-date witness of Theorem S3 (ii): observed matrices diag(a_t, b_t), tied (the identity) at the middle
      date; candidate population matrices with a simple leading eigenvalue at every date (at the middle date
      diag(e^0.01, e^-0.01) in the first sequence and its rotation by 45 degrees in the second); both sequences lie
      in every region of radius 0.1, the first keeps e_1 and ends at rank 2, the second turns in steps of at most
      18 degrees and ends on e_2 at rank 1;
  (e) the ratio of the group bound to theta*: limits 2 as l falls to 2 rho and 2/(1 + exp(-rho)) as l grows;
  (f) lenses: the precision has the eigenspaces of the covariance with ranks reversed; rescaling the variables
      leaves the correlation matrix, hence every correlation-lens turn, unchanged and changes covariance-lens turns.
Writes replay/carried_checks_out.json. Plain Python 3 and NumPy.
  python3 replay/carried_checks.py           write the output
  python3 replay/carried_checks.py --check   require the output to equal what this script writes
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261207


def sym(M):
    return (M + M.T) / 2


def frame(M):
    w, V = np.linalg.eigh(sym(M))
    o = np.argsort(w)[::-1]
    return V[:, o], w[o]


def sqrtm(M):
    w, V = np.linalg.eigh(sym(M))
    return V @ np.diag(np.sqrt(w)) @ V.T


def member(Sh, rho, rng, boundary):
    """A matrix of the Thompson region of radius rho about Sh."""
    R = sqrtm(Sh)
    O, _ = np.linalg.qr(rng.standard_normal(Sh.shape))
    h = rng.uniform(-rho, rho, Sh.shape[0])
    if boundary:
        h[rng.integers(Sh.shape[0])] = rho * rng.choice([-1.0, 1.0])
    return sym(R @ O @ np.diag(np.exp(h)) @ O.T @ R)


def dT(A, B):
    w = np.linalg.eigvals(np.linalg.solve(A, B)).real
    return float(np.max(np.abs(np.log(w))))


def thetastar(rho, ell):
    return 0.5 * math.asin(math.sinh(rho) / math.sinh(ell / 2))


def groupbound(rho, ell):
    return math.asin(math.sinh(rho / 2) / math.sinh((ell - rho) / 2))


def check_a(rng):
    worst, n = 0.0, 0
    for k in range(5000):
        ev = np.sort(np.exp(rng.uniform(-2, 2, 4)))[::-1]
        V, _ = np.linalg.qr(rng.standard_normal((4, 4)))
        Sh = sym(V @ np.diag(ev) @ V.T)
        lg = np.log(ev)
        rho = rng.uniform(0.01, 0.4)
        Q, _ = frame(member(Sh, rho, rng, k % 2 == 0))
        for r in range(4):
            gaps = ([lg[r - 1] - lg[r]] if r > 0 else []) + ([lg[r] - lg[r + 1]] if r < 3 else [])
            ell = min(gaps)
            if ell <= 2 * rho or math.sinh(rho / 2) >= math.sinh((ell - rho) / 2):
                continue
            n += 1
            ang = math.acos(min(1.0, abs(float(V[:, r] @ Q[:, r]))))
            worst = max(worst, ang / groupbound(rho, ell))
    return {'lines_checked': n, 'largest_angle_over_bound': round(worst, 6)}


def check_b(rng):
    worst, attain = 0.0, 0.0
    for _ in range(2000):
        ell = rng.uniform(0.05, 3.0)
        rho = rng.uniform(0.005, 0.495 * ell)
        th = thetastar(rho, ell)
        Sh = np.diag([math.exp(ell / 2), math.exp(-ell / 2)])
        for b in range(3):
            Q, _ = frame(member(Sh, rho, rng, True))
            worst = max(worst, math.acos(min(1.0, abs(Q[0, 0]))) / th)
        B = math.sinh(ell / 2) * math.cosh(rho)
        C = math.cosh(ell / 2) * math.sinh(rho)
        x = math.acos(-C / B)
        W = math.cosh(rho) * np.eye(2) + math.sinh(rho) * np.array([[math.cos(x), math.sin(x)], [math.sin(x), -math.cos(x)]])
        R = sqrtm(Sh)
        S = sym(R @ W @ R)
        assert dT(Sh, S) <= rho + 1e-12
        Q, _ = frame(S)
        attain = max(attain, abs(math.acos(min(1.0, abs(Q[0, 0]))) - th))
    return {'largest_angle_over_thetastar': round(worst, 6), 'attainment_error_rad': '%.0e' % max(attain, 1e-16)}


def check_c(rng):
    n, p, m = 40, 4, 5000
    V, _ = np.linalg.qr(rng.standard_normal((p, p)))
    sigmas = [np.eye(p), sym(V @ np.diag([9.0, 3.0, 1.0, 0.2]) @ V.T)]
    samples = []
    for Sig in sigmas:
        L = np.linalg.cholesky(Sig)
        d = []
        for _ in range(m):
            X = rng.standard_normal((n, p)) @ L.T
            d.append(dT(Sig, sym(np.cov(X.T, ddof=1))))
        samples.append(np.sort(d))
    a, b = samples
    grid = np.concatenate([a, b])
    ks = float(np.max(np.abs(np.searchsorted(a, grid, side='right') / m - np.searchsorted(b, grid, side='right') / m)))
    crit = 1.949 * math.sqrt(2.0 / m)
    return {'ks_statistic': round(ks, 4), 'critical_0_001': round(crit, 4), 'recordings': n, 'dimension': p,
            'draws_each': m}


def rot2(d):
    a = math.radians(d)
    return np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])


def check_d():
    ab = [(2, 1), (1.5, 1), (1.1, 1), (1, 1), (1, 1.1), (1, 1.5), (1, 2)]
    phi = [0, 12, 30, 45, 60, 78, 90]
    obs = [np.diag([a, b]).astype(float) for a, b in ab]           # the observed matrices; the identity at date 3
    S, Sp = [], []
    for t, ((a, b), f) in enumerate(zip(ab, phi)):
        big, small = max(a, b), min(a, b)
        if t == 3:                                                # candidate matrices at the tie: a simple leading
            big, small = math.exp(0.01), math.exp(-0.01)          # eigenvalue, at Thompson distance 0.01
            S.append(np.diag([big, small]))
        else:
            S.append(obs[t].copy())
        Sp.append(sym(rot2(f) @ np.diag([big, small]) @ rot2(f).T))
    gaps = [math.log(w[0] / w[1]) for w in (frame(M)[1] for M in S + Sp)]
    lead_first = [abs(frame(M)[0][0, 0]) for M in S]              # |e_1 component| of the leading eigenvector
    rank_e1_end = 1 + int(abs(frame(S[-1])[0][0, 1]) > abs(frame(S[-1])[0][0, 0]))
    lead_second = [math.degrees(math.atan2(abs(frame(M)[0][1, 0]), abs(frame(M)[0][0, 0]))) for M in Sp]
    steps = [abs(lead_second[i + 1] - lead_second[i]) for i in range(6)]
    lead_end = frame(Sp[-1])[0][:, 0]
    return {'largest_distance_first_sequence': round(max(dT(o, s) for o, s in zip(obs, S)), 6),
            'largest_distance_second_sequence': round(max(dT(o, s) for o, s in zip(obs, Sp)), 6),
            'distance_at_tie_both': round(dT(obs[3], S[3]), 6),
            'smallest_log_gap_of_any_candidate': round(min(gaps), 6),
            'first_sequence_e1_leads_to_date_3': all(x > 0.999 for x in lead_first[:4]),
            'first_sequence_line_e1_rank_at_end': rank_e1_end,
            'second_sequence_leading_lines_deg': [round(x, 6) for x in lead_second],
            'largest_step_deg': round(max(steps), 6),
            'second_sequence_ends_on_e2_rank1': bool(abs(abs(lead_end[1]) - 1) < 1e-12)}


def check_e():
    rho = 0.1
    near = groupbound(rho, 2 * rho + 1e-9) / thetastar(rho, 2 * rho + 1e-9)
    far = groupbound(rho, 30.0) / thetastar(rho, 30.0)
    return {'ratio_near_2rho': round(near, 4), 'ratio_large_gap': round(far, 6),
            'limit_large_gap': round(2 / (1 + math.exp(-rho)), 6)}


def check_f(rng):
    worst_prec, worst_cor, moved = 0.0, 0.0, 0.0
    for _ in range(500):
        A = rng.standard_normal((5, 5))
        Sig = sym(A @ A.T + 0.1 * np.eye(5))
        Q, w = frame(Sig)
        Qp, wp = frame(np.linalg.inv(Sig))
        for k in range(5):
            worst_prec = max(worst_prec, 1 - abs(float(Q[:, k] @ Qp[:, 4 - k])))
        A2 = rng.standard_normal((5, 5))
        Sig2 = sym(A2 @ A2.T + 0.1 * np.eye(5))
        D = np.diag(np.exp(rng.uniform(-1, 1, 5)))
        def cor(M):
            d = np.sqrt(np.diag(M))
            return M / np.outer(d, d)
        def turn(M1, M2):
            u, v = frame(M1)[0][:, 0], frame(M2)[0][:, 0]
            return math.degrees(math.acos(min(1.0, abs(float(u @ v)))))
        worst_cor = max(worst_cor, float(np.max(np.abs(cor(D @ Sig @ D) - cor(Sig)))),
                        float(np.max(np.abs(cor(D @ Sig2 @ D) - cor(Sig2)))))
        moved = max(moved, abs(turn(Sig, Sig2) - turn(D @ Sig @ D, D @ Sig2 @ D)))
    return {'precision_reversal_worst_1_minus_overlap': '%.0e' % max(worst_prec, 1e-16),
            'correlation_matrix_change_worst': '%.0e' % max(worst_cor, 1e-16),
            'covariance_turn_change_largest_deg': round(moved, 3)}


def main():
    rng = np.random.default_rng(SEED)
    out = {'seed': SEED, 'a_group_bound': check_a(rng), 'b_identified_cone': check_b(rng),
           'c_gaussian_pivot': check_c(rng), 'd_seven_dates': check_d(), 'e_bound_over_cone': check_e(),
           'f_lenses': check_f(rng)}
    ok = (out['a_group_bound']['largest_angle_over_bound'] <= 1 and
          out['b_identified_cone']['largest_angle_over_thetastar'] <= 1 + 1e-9 and
          float(out['b_identified_cone']['attainment_error_rad']) < 1e-9 and
          out['c_gaussian_pivot']['ks_statistic'] < out['c_gaussian_pivot']['critical_0_001'] and
          out['d_seven_dates']['largest_distance_second_sequence'] <= 0.1 and
          out['d_seven_dates']['largest_distance_first_sequence'] <= 0.1 and
          out['d_seven_dates']['smallest_log_gap_of_any_candidate'] > 0 and
          out['d_seven_dates']['first_sequence_e1_leads_to_date_3'] and
          out['d_seven_dates']['first_sequence_line_e1_rank_at_end'] == 2 and
          out['d_seven_dates']['second_sequence_ends_on_e2_rank1'] and
          out['d_seven_dates']['largest_step_deg'] <= 18 + 1e-9 and
          float(out['f_lenses']['precision_reversal_worst_1_minus_overlap']) < 1e-9 and
          float(out['f_lenses']['correlation_matrix_change_worst']) < 1e-12 and
          out['f_lenses']['covariance_turn_change_largest_deg'] > 1)
    out['verdict'] = 'holds' if ok else 'FAILS'
    return out


if __name__ == '__main__':
    res = main()
    text = json.dumps(res, indent=1, sort_keys=True) + '\n'
    path = os.path.join(HERE, 'carried_checks_out.json')
    if '--check' in sys.argv:
        same = os.path.exists(path) and open(path).read() == text
        print('carried_checks_out.json', 'equal' if same else 'DIFFERS')
        sys.exit(0 if same else 1)
    open(path, 'w').write(text)
    print(json.dumps(res, indent=1))
