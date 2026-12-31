"""E6 (descriptive, added after E1-E5): how often is the horizon in the benefit set B?

Every 5th control tick the risks p_i are recomputed from an exact rollout, for the warm start U0 (what
the solver is given) and for the returned controls U. With n active pairs a tick is
  idle    max p <= eps/n             uniform and joint allocation both charge nothing
  B       sum p <= eps, max p > eps/n, max p <= delta_max    joint is free, uniform is not
  B_cap   as B but max p > delta_max: the cap delta_max makes joint allocation charge too
  over    sum p > eps                 both charge
"""
import concurrent.futures as cf
import csv
import sys

import numpy as np
from e4_solver import DT, K, N, rk4
from runner import ROOT, Config, run_episode
from scipy.special import ndtr

F = None


def risks(I, U):
    global F
    if F is None:
        F = rk4().mapaccum(N)
    X = np.array(F(I["x_hat"], U.T)).T                                   # x_1..x_N
    on = I["slot_active"] > 0.5
    d = X[:, None, :3] - I["slot_pred"][:, 1:].transpose(1, 0, 2)         # N,K,3
    y = np.einsum("sij,ksj->ksi", I["slot_s_mat"].reshape(K, 3, 3), d)
    sg = I["slot_sigma_w"][1:]
    ok = on[None, :] & (sg > 1e-12)
    p = ndtr((1 - np.sqrt((y ** 2).sum(-1) + 1e-6)) / np.where(ok, sg, 1.0))
    return p[ok]


def label(p, eps, cap):
    if not len(p) or p.max() <= eps / len(p):
        return "idle"
    if p.sum() > eps:
        return "over"
    return "B" if p.max() <= cap else "B_cap"


def job(a):
    c, seed = a
    n = {f"{w}_{k}": 0 for w in ("U0", "U") for k in ("idle", "B", "B_cap", "over")}
    tot, buf = 0, np.zeros((), DT)

    def on_step(k, t, x, out, ctrl, L):
        nonlocal tot
        if k % 5 or L.ccmpc_get_instance(ctrl, buf.ctypes.data) != 1:
            return
        tot += 1
        for w in ("U0", "U"):
            n[f"{w}_{label(risks(buf, buf[w]), float(buf['eps']), float(buf['d_max']))}"] += 1

    r = run_episode(c, seed, on_step=on_step)
    return {"config": c.name, "mode": c.mode, "n_obs": c.n_obs, "eps": r["eps"], "seed": seed, "outcome": r["outcome"], "ticks": tot, **n}


if __name__ == "__main__":
    if sys.argv[1:2] == ["random"]:                                  # E6b
        cfg = [Config(f"random/{m}@{e:g}", mode=m, scenario="random", n_obs=14, duration_s=60.0, options=(("record_instance", 1), ("total_eps", e)))
               for e in (0.02, 0.10) for m in ("OPT", "UNI")]
        out = ROOT / "paper/results/e6b_benefit_set_random.csv"
    else:
        cfg = [Config(f"n{n}/{m}@{e:g}", mode=m, n_obs=n, options=(("record_instance", 1), ("total_eps", e)))
               for n in (8, 20) for e in (0.02, 0.10) for m in ("OPT", "UNI")]
        out = ROOT / "paper/results/e6_benefit_set.csv"
    with cf.ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 22) as ex:
        rows = list(ex.map(job, [(c, s) for c in cfg for s in range(1800, 1860)], chunksize=2))
    with out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    import pandas as pd
    g = pd.DataFrame(rows).groupby("config", sort=False).sum(numeric_only=True)
    k = [c for c in g if c.startswith("U")]
    print((100 * g[k].div(g.ticks, axis=0)).round(1).to_string())
