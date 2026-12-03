"""radii.py -- the calibrated radii of the experiment's regions.

For Gaussian recordings the Thompson distance between the sample covariance of m recordings and the population
covariance has the law of max |log eig(W_p(m)/m)|, whatever the population.  The radius for a sequence of T dates
is the 0.95^(1/T) quantile of that law, so that the regions of all T dates contain their population matrices
together with probability 0.95.  Quantiles from 10^6 draws for each (p, m): p in 3, 10; m = 128 K, K in 10, 100,
1000; T in 5, 10, 100.  Seed 20261202.  Writes radii.json; --check compares with it to within 1e-12 (the
last digits of an eigenvalue depend on the linear algebra library; the experiment reads the stored file).
  python3 radii.py [--check]
"""
import os
import sys
import json

import numpy as np

import mc_core as mc

SEED = 20261202
out = {"radii": {}}
rng = np.random.default_rng(SEED)
for p in (3, 10):
    for K in (10, 100, 1000):
        m = mc.N_TRIALS * K
        piv = np.concatenate([mc.pivot_from_A(mc.bartlett(rng, (100000,), p, m), m) for _ in range(10)])
        for T in (5, 10, 100):
            out["radii"]["p%d_K%d_T%d" % (p, K, T)] = float(np.quantile(piv, 0.95 ** (1.0 / T)))
HERE = os.path.dirname(os.path.abspath(__file__))
path = os.path.join(HERE, "radii.json")
if "--check" in sys.argv:
    old = json.load(open(path))["radii"]
    worst = max(abs(old[k] - v) for k, v in out["radii"].items())
    assert set(old) == set(out["radii"]) and worst < 1e-12, "radii.json differs from what this script computes"
    print("radii.json reproduced; largest difference %.1e" % worst)
else:
    json.dump(out, open(path, "w"), indent=1)
    for k, v in out["radii"].items():
        print(k, round(v, 4))
