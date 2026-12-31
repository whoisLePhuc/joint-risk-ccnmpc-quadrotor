"""Numerical check of Prop. 2, and of how the allocation penalty compares with the allocation-free ones on recorded plans.

W(p) = min of sum phi(p_i - delta_i) over 0 <= delta_i <= cap, sum delta_i <= eps (rho = 0).
"""
import concurrent.futures as cf

import numpy as np
import pandas as pd
from e4_solver import record
from e6_benefit_set import risks
from scipy.optimize import minimize

W1, ETA, W2 = 42000.0, 0.003, 4.5e5


def phi(g):
    g = np.maximum(g, 0)
    return np.where(g < ETA, (W1 / 2 / ETA + W2) * g * g, W1 * (g - ETA / 2) + W2 * g * g)


def waterfill(p, eps, cap):
    """Residuals r_i = clip(r, (p_i - cap)+, p_i) of Prop. 2."""
    lo = np.maximum(p - cap, 0)
    need = max(p.sum() - eps, lo.sum())
    a, b = 0.0, p.max()
    for _ in range(100):
        r = (a + b) / 2
        a, b = (r, b) if np.clip(r, lo, p).sum() < need else (a, r)
    return np.clip(b, lo, p)


def random_check(trials=200):
    """Prop. 2 against SLSQP on random small problems; also the bounds n phi(e/n) <= W <= phi(e) for cap >= eps."""
    r, worst = np.random.default_rng(0), 0.0
    for _ in range(trials):
        n, eps = int(r.integers(2, 9)), 0.1
        p = r.exponential(r.uniform(0.01, 0.12), n) * (r.random(n) < 0.8)
        cap = r.choice([0.05, 0.1])
        w = phi(waterfill(p, eps, cap)).sum()
        best = min(minimize(lambda d: phi(p - d).sum() / 1e3, d0, jac=lambda d: -np.where(p - d <= 0, 0, np.where(p - d < ETA, (W1 / ETA + 2 * W2) * (p - d), W1 + 2 * W2 * (p - d))) / 1e3,
                            bounds=[(0, cap)] * n, constraints={"type": "ineq", "fun": lambda d: eps - d.sum()}, method="SLSQP", options={"maxiter": 500, "ftol": 1e-13}).fun * 1e3
                   for d0 in (np.full(n, min(cap, eps / n)), np.minimum(cap, p * min(1, eps / max(p.sum(), 1e-9)))))
        worst = max(worst, (w - best) / max(best, 1.0))
        if cap >= eps:
            e = max(p.sum() - eps, 0)
            assert n * phi(e / n) - 1e-6 <= w <= phi(e) + 1e-6
    return worst


def job(seed):
    R = []
    for I in record(seed, every=10):
        for w in ("U0", "U"):
            p, eps, n = risks(I, I[w]), float(I["eps"]), int(I["n_act"])
            floor = float(I["d_min"])
            e = p.sum() - eps
            q = {"plan": w, "n": n, "over": e > 0, "B": e <= 0 and p.max() > eps / n, "floor_blocks": e <= 0 and p.max() > eps / n and np.maximum(p, floor).sum() > eps}
            if e > 0:
                r = waterfill(p, eps, eps)
                q |= {"carriers": int((r > 0.5 * r.max()).sum()), "no_cap_binds": p.min() >= e / n, "pmax_over_dbar": p.max() > 0.05,
                      "W/DIRECT_N": phi(r).sum() / (n * phi(e / n)), "W/DIRECT": phi(r).sum() / phi(e), "Wcap/W": phi(waterfill(p, eps, 0.05)).sum() / phi(r).sum()}
            R.append(q)
    return R


if __name__ == "__main__":
    print("Prop. 2 against SLSQP, worst relative excess:", random_check())
    with cf.ProcessPoolExecutor(6) as ex:
        d = pd.DataFrame([x for q in ex.map(job, range(1300, 1320)) for x in q])
    for w, g in d.groupby("plan"):
        o = g[g.over].drop(columns=["plan", "over", "B", "floor_blocks"]).astype(float)
        print(f"\n{w}: {len(g)} plans, {len(o)} over budget; in B {g.B.mean():.3f}, of these the floor on delta blocks a free allocation in {g[g.B].floor_blocks.mean():.3f}")
        print(o.quantile([.25, .5, .75]).round(3).to_string()); print("share no_cap_binds", o.no_cap_binds.mean(), " share p_max > 0.05:", round(o.pmax_over_dbar.mean(), 3))
