"""Analysis of D1 to D3 by the rules of PROTOCOL.md. Usage: python analyse.py [results dir]"""
import csv
import math
import pathlib
import sys
from collections import defaultdict

import numpy as np

RES = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 and pathlib.Path(sys.argv[1]).is_dir() else pathlib.Path(__file__).resolve().parents[1] / "results"
CON = [("C1", "UNI_sum_G", "UNI_sum"), ("C2", "UNI_sum_G", "OPT_sum"), ("C3", "OPT_sum_G", "UNI_sum_G")]


def load(name):
    d = defaultdict(dict)
    for r in csv.DictReader(open(RES / name, encoding="utf-8")):
        d[r["config"]][int(r["seed"])] = r
    return d


def paired(d, a, b, f, scale=100.0):
    s = sorted(d[a].keys() & d[b].keys())
    x, g = scale * np.array([float(f(d[a][q])) - float(f(d[b][q])) for q in s]), np.random.default_rng(0)
    bs = np.concatenate([x[g.integers(0, len(x), (500, len(x)))].mean(1) for _ in range(20)])
    nz = np.abs(x[x != 0])
    if len(nz) == 0 or np.ptp(nz) == 0:      # differences of yes/no outcomes: the sign-flip test is an exact binomial test
        k = int(min((x > 0).sum(), (x < 0).sum()))
        p = min(1.0, 2.0 * sum(math.comb(len(nz), i) for i in range(k + 1)) / 2 ** len(nz))
        return x.mean(), *np.percentile(bs, [2.5, 97.5, 5, 95]), p
    fl = np.concatenate([(g.choice([-1.0, 1.0], (500, len(nz))) * nz).sum(1) for _ in range(40)]) / len(x)
    return x.mean(), *np.percentile(bs, [2.5, 97.5, 5, 95]), (1 + (np.abs(fl) >= abs(x.mean()) - 1e-12).sum()) / (len(fl) + 1)


def holm(ps):
    out, run = np.zeros(len(ps)), 0.0
    for k, i in enumerate(np.argsort(ps)):
        run = max(run, (len(ps) - k) * ps[i])
        out[i] = min(1.0, run)
    return out


def within(limit):
    return lambda r: r["outcome"] == "safe" and float(r["t_end_s"]) <= limit


def coll(r):
    return r["outcome"] == "collision"


def rates(d, scene, limit):
    for c in [k for k in d if k.startswith(scene + "_")]:
        R = list(d[c].values())
        e = 100 * np.mean([int(r["gate3"]) / int(r["ticks"]) for r in R])
        print(f"  {c:20s} safe in {limit:g} s {100 * np.mean([within(limit)(r) for r in R]):5.1f} | full time {100 * np.mean([within(1e9)(r) for r in R]):5.1f} | collision {100 * np.mean([coll(r) for r in R]):4.2f} | emergency {e:.2f} % | {np.mean([float(r['solve_mean_ms']) for r in R]):.2f} ms (n={len(R)})")


def show(v, p=None):
    return f"{v[0]:+5.1f} [{v[1]:5.1f},{v[2]:5.1f}] 90% [{v[3]:5.1f},{v[4]:5.1f}]" + (f" Holm p={p:.4f}" if p is not None else f" p={v[5]:.4f}")


if __name__ == "__main__":
    d, lim = load("d1_main.csv"), {"fixed": 55.0, "random": 60.0}
    for sc in lim:
        rates(d, sc, lim[sc])
    for name, f in (("PRIMARY safe within limit", within), ("COLLISION", lambda _: coll), ("SECONDARY safe, full time", lambda _: within(1e9))):
        r = {(sc, h): paired(d, f"{sc}_{a}", f"{sc}_{b}", f(lim[sc])) for sc in lim for h, a, b in CON}
        print(name)
        for (k, v), p in zip(r.items(), holm([v[5] for v in r.values()])):
            print(f"  {k[0]:6s} {k[1]} {show(v, p)}")
    if (RES / "d2_density.csv").exists():
        d = load("d2_density.csv")
        print("D2")
        for n in (10, 18):
            rates(d, f"random{n}", 60.0)
            for h, a, b in CON[:2]:
                print(f"  {h} safe {show(paired(d, f'random{n}_{a}', f'random{n}_{b}', within(60.0)))} | coll {show(paired(d, f'random{n}_{a}', f'random{n}_{b}', coll))}")
    if (RES / "d3_share.csv").exists():
        d = load("d1_main.csv")
        d.update(load("d3_share.csv"))
        print("D3")
        for sc in lim:
            rates({c: v for c, v in d.items() if "UNI" in c}, sc, lim[sc])
        for name, f in (("PRIMARY safe within limit", within), ("COLLISION", lambda _: coll), ("SECONDARY safe, full time", lambda _: within(1e9))):
            r = {}
            for sc in lim:
                g, k = f(lim[sc]), {c: d[f"{sc}_UNI_{c}"] for c in ("sum", "sum_G", "share", "share_G")}
                r[sc, "E1"] = paired(d, f"{sc}_UNI_sum_G", f"{sc}_UNI_share_G", g)
                r[sc, "E2"] = paired(d, f"{sc}_UNI_share_G", f"{sc}_UNI_share", g)
                # interaction per seed, as a paired contrast of two synthetic cells
                syn = {"a": {s: float(g(k["sum_G"][s])) - float(g(k["sum"][s])) for s in k["sum"]}, "b": {s: float(g(k["share_G"][s])) - float(g(k["share"][s])) for s in k["sum"]}}
                r[sc, "E3"] = paired(syn, "a", "b", float)
                r[sc, "P2 (D1 seeds)"] = paired(d, f"{sc}_UNI_sum", f"{sc}_UNI_share", g)
            main = [k for k in r if k[1][0] == "E"]
            adj = dict(zip(main, holm([r[k][5] for k in main])))
            print(name)
            for k, v in r.items():
                print(f"  {k[0]:6s} {k[1]} {show(v, adj.get(k))}")
