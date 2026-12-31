"""Numerical check of the propositions of the paper on random instances. Exit code 0 = no violation."""
import sys
from math import factorial

import numpy as np

g = np.random.default_rng(0)


def al_min(p, lam, rho, eps):
    """min over 0 <= delta, sum(delta) <= eps of rho/2 * sum (p + lam/rho - delta)_+^2, by bisection on the common residual."""
    a = p + lam / rho
    if a.sum() <= eps:
        return 0.0
    lo, hi = 0.0, a.max()
    for _ in range(60):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if np.maximum(a - m, 0).sum() > eps else (lo, m)
    return rho / 2 * (np.minimum(a, hi) ** 2).sum()


bad = {"elimination": 0, "nested": 0, "AL bounds": 0}
seen = {"in B": 0, "G > 0": 0}
for _ in range(20000):
    n = int(g.integers(1, 30))
    eps, rho = g.uniform(0.01, 0.3), 10 ** g.uniform(0, 6)
    p = np.minimum(g.exponential(g.uniform(0.1, 2) * eps / n, n), 1.0)
    dmin, dmax = g.uniform(0, 1) * eps / n, g.uniform(1, 5) * eps / n
    sum_test = p.max() <= dmax and np.maximum(dmin, p).sum() <= eps
    share_test = bool((p <= eps / n).all())
    # feasibility of {p <= delta, delta in Delta} by greedy filling from the lower bounds, independent of the formula
    delta, budget = np.full(n, dmin), eps - n * dmin
    need = np.maximum(p - delta, 0)
    feasible = bool((dmin + need <= dmax).all() and budget - need.sum() >= -1e-15)
    bad["elimination"] += feasible != sum_test and abs(np.maximum(dmin, p).sum() - eps) > 1e-12
    bad["nested"] += (share_test and not sum_test) or ((share_test or sum_test) and p.sum() > eps * (1 + 1e-12))
    seen["in B"] += sum_test and not share_test
    lam = g.exponential(rho * eps / n, n) * (g.random(n) < 0.5)
    G, m = max(0.0, lam.sum() + rho * (p.sum() - eps)), al_min(p, lam, rho, eps)
    seen["G > 0"] += G > 0
    bad["AL bounds"] += not (G * G / (2 * rho * n) * (1 - 1e-6) - 1e-12 <= m <= G * G / (2 * rho) * (1 + 1e-6) + 1e-12)
print("violations", bad, "| informative cases", seen)
for n in (2, 3):
    x = g.random((400000, n))
    s = x.sum(1) <= 1
    print(f"n={n}: square / simplex = {((x <= 1 / n).all(1) & s).sum() / s.sum():.3f}, formula {factorial(n) / n**n:.3f}")
sys.exit(any(bad.values()))
