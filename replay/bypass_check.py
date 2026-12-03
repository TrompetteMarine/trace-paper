"""Exact check of the through- and bypass thresholds (Propositions 1 to 3), on random dated graphs.
Vertices (t, r): date t = 0..T-1, label r = 0..p_t-1. Eligible edges (a, b) with 1 <= t_b - t_a <= L (visit cap on the
original grid), weight = turn in degrees. Route cost = largest turn. B(f, y) = least route cost (+inf if none),
B(f, f) = 0. For an interior z: M_z = max(B(f,z), B(z,y)); A_z = least cost with z deleted, dates and remaining
edges unchanged. Claims checked:
 (1) M_z is the least cost of a route through z (brute force over all routes);
 (2) A_z = min( min over z' != z at date t_z of M_z', min over edges (a,b) with t_a < t_z < t_b of
              max(B(f,a), w_ab, B(b,y)) )   [bypass by another label at that date or by one spanning edge];
 (3) min(M_z, A_z) = B(f, y) for every interior z;
 (4) the four-way classification at eps: compulsory iff every passing route uses z, etc.;
 (5) exclusion cut: if B(f,y) > eps, the set R reachable by passing edges does not contain y and every eligible
     edge leaving R has turn > eps.
"""
import itertools, math, random
INF = math.inf

def build(T, p, L, rng, density=0.7):
    V = [(t, r) for t in range(T) for r in range(p[t])]
    E = {}
    for a in V:
        for b in V:
            if 1 <= b[0] - a[0] <= L and rng.random() < density:
                E[(a, b)] = rng.choice([rng.uniform(0, 40), round(rng.uniform(0, 40), 0)])  # ties included
    return V, E

def fwd(V, E, f, removed=None):
    B = {v: INF for v in V}; B[f] = 0.0
    for v in sorted(V):
        if v == removed or B[v] == INF: continue
        for (a, b), w in E.items():
            if a == v and b != removed:
                B[b] = min(B[b], max(B[v], w))
    return B

def bwd(V, E, y):
    C = {v: INF for v in V}; C[y] = 0.0
    for v in sorted(V, reverse=True):
        if C[v] == INF: continue
        for (a, b), w in E.items():
            if b == v:
                C[a] = min(C[a], max(C[v], w))
    return C

def routes(V, E, f, y):
    out = {}
    for (a, b) in E: out.setdefault(a, []).append(b)
    stack = [(f, [f], 0.0)]
    while stack:
        v, path, c = stack.pop()
        if v == y: yield path, c; continue
        for b in out.get(v, []):
            if b[0] <= y[0]:
                stack.append((b, path + [b], max(c, E[(v, b)])))

rng = random.Random(20261130); n_checked = 0; n_class = {'compulsory': 0, 'optional': 0, 'absent': 0, 'unreachable': 0}
for trial in range(400):
    T = rng.randint(3, 7); L = rng.randint(1, 3); p = [rng.randint(1, 3) for _ in range(T)]
    V, E = build(T, p, L, rng)
    f = (0, rng.randrange(p[0])); y = (T - 1, rng.randrange(p[-1]))
    Bf = fwd(V, E, f); By = bwd(V, E, y)
    R = list(routes(V, E, f, y)); best = min((c for _, c in R), default=INF)
    assert best == Bf[y]
    for z in V:
        if z in (f, y) or not (f[0] < z[0] < y[0]): continue
        M = max(Bf[z], By[z])
        through = min((c for path, c in R if z in path), default=INF)
        assert through == M, (M, through)                                   # (1)
        A_brute = fwd(V, E, f, removed=z)[y]
        A_route = min((c for path, c in R if z not in path), default=INF)
        assert A_brute == A_route
        same = min((max(Bf[w], By[w]) for w in V if w[0] == z[0] and w != z), default=INF)
        span = min((max(Bf[a], w, By[b]) for (a, b), w in E.items() if a[0] < z[0] < b[0]), default=INF)
        assert min(same, span) == A_brute, (same, span, A_brute)             # (2)
        assert min(M, A_brute) == Bf[y]                                       # (3)
        for eps in (5.0, 10.0, 17.0, 20.0, 25.0, 30.0, 40.0):
            passing = [path for path, c in R if c <= eps]
            if M <= eps < A_brute: cls = 'compulsory'; assert passing and all(z in q for q in passing)
            elif M <= eps and A_brute <= eps: cls = 'optional'; assert any(z in q for q in passing) and any(z not in q for q in passing)
            elif A_brute <= eps < M: cls = 'absent'; assert passing and not any(z in q for q in passing)
            else: cls = 'unreachable'; assert not passing
            n_class[cls] += 1                                                 # (4)
        n_checked += 1
    for eps in (10.0, 20.0):
        if Bf[y] > eps:                                                        # (5)
            reach = {f}; changed = True
            while changed:
                changed = False
                for (a, b), w in E.items():
                    if a in reach and b not in reach and w <= eps: reach.add(b); changed = True
            assert y not in reach and all(w > eps for (a, b), w in E.items() if a in reach and b not in reach)
print('bypass check: %d interior labels on 400 random dated graphs; classes %s; all five claims hold' % (n_checked, n_class))
