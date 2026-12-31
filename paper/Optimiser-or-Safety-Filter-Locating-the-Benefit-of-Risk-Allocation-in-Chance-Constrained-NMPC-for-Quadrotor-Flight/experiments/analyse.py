"""Analysis of F1-F4 by the rules of PROTOCOL.md. Usage: python analyse.py f1|f2|f3|f4 [results dir]"""
from __future__ import annotations

import csv
import pathlib
import sys
from collections import defaultdict

import numpy as np

RES = pathlib.Path(__file__).resolve().parents[1] / "results"
B, P = 10000, 20000
PRIMARY = [("P1", "OPT_sum", "UNI_share"), ("P2", "UNI_sum", "UNI_share"), ("P3", "OPT_sum", "UNI_sum"), ("P4", "SUM_sum", "OPT_sum")]


def load(*names, res=RES):
    d = defaultdict(dict)
    for n in names:
        for r in csv.DictReader(open(pathlib.Path(res) / n, encoding="utf-8")):
            d[r["config"]][int(r["seed"])] = r
    return d


def col(d, cfg, f, seeds):
    return np.array([f(d[cfg][s]) for s in seeds], float)


SAFE = lambda r: r["outcome"] == "safe"            # noqa: E731
COLL = lambda r: r["outcome"] == "collision"       # noqa: E731
EMERG = lambda r: int(r["gate3"]) / int(r["ticks"])  # noqa: E731


def paired(d, a, b, f, scale=100.0, seed=0):
    """mean, 95 % and 90 % bootstrap CI, sign-flip p of f(a) - f(b) over common seeds."""
    s = sorted(d[a].keys() & d[b].keys())
    x = scale * (col(d, a, f, s) - col(d, b, f, s))
    g = np.random.default_rng(seed)
    n = len(x)
    bs = np.concatenate([x[g.integers(0, n, (500, n))].mean(1) for _ in range(B // 500)])
    nz = np.abs(x[x != 0])
    m = x.mean()
    fl = np.concatenate([(g.choice([-1.0, 1.0], (500, len(nz))) * nz).sum(1) for _ in range(P // 500)]) / n if len(nz) else np.zeros(P)
    p = (1 + (np.abs(fl) >= abs(m) - 1e-12).sum()) / (P + 1)
    return dict(n=n, m=m, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), lo90=np.percentile(bs, 5), hi90=np.percentile(bs, 95), p=p)


def holm(ps):
    o, out, run = np.argsort(ps), np.zeros(len(ps)), 0.0
    for k, i in enumerate(o):
        run = max(run, (len(ps) - k) * ps[i])
        out[i] = min(1.0, run)
    return out


def fmt(r, p=None):
    return f"{r['m']:+5.1f} [{r['lo']:5.1f},{r['hi']:5.1f}] n={r['n']}" + (f" Holm p={p:.4f}" if p is not None else "")


def rates(d, scene, cells):
    print(f"{'':22s} safe  coll  time | gate0..3 %              | plans: sum-test share-test in B  S>eps | ms")
    for c in cells:
        R = list(d[f"{scene}_{c}"].values())
        T = sum(int(r["ticks"]) for r in R)
        q = lambda k: 100 * sum(int(r[k]) for r in R) / T   # noqa: E731
        o = [100 * np.mean([r["outcome"] == k for r in R]) for k in ("safe", "collision", "timeout")]
        print(f"{scene + '_' + c:22s} {o[0]:5.1f} {o[1]:5.1f} {o[2]:5.1f} | " + " ".join(f"{q(f'gate{i}'):5.2f}" for i in range(4))
              + f" | {q('plan_ok_sum'):6.1f} {q('plan_ok_share'):6.1f} {q('plan_in_B'):6.1f} {q('plan_over_eps'):6.2f} | {np.mean([float(r['solve_mean_ms']) for r in R]):.2f} (n={len(R)})")


def f1(res=RES):
    d = load("f1_factorial.csv", "f1_extra_cells.csv", res=res)
    for sc in ("fixed", "random"):
        rates(d, sc, ["OPT_sum", "UNI_share", "UNI_sum", "SUM_sum", "OPT_share", "SUM_share", "OPT_off", "UNI_off", "SUM_off"])
    out = {}
    for name, f in (("safe", SAFE), ("collision", COLL)):
        r = {(sc, h): paired(d, f"{sc}_{a}", f"{sc}_{b}", f) for sc in ("fixed", "random") for h, a, b in PRIMARY}
        hp = dict(zip(r, holm([v["p"] for v in r.values()])))
        print(f"\nPRIMARY, {name}")
        for sc in ("fixed", "random"):
            for h, a, b in PRIMARY:
                v = r[sc, h]
                eq = f"  90% CI [{v['lo90']:.1f},{v['hi90']:.1f}]" if h in ("P3", "P4") else ""
                print(f"  {sc:6s} {h} {a} - {b}: {fmt(v, hp[sc, h])}{eq}")
        out[name] = (r, hp)
    print("\nSECONDARY (uncorrected)")
    for sc in ("fixed", "random"):
        for name, f in (("safe", SAFE), ("coll", COLL)):
            for a, b in (("OPT_share", "UNI_share"), ("OPT_sum", "OPT_share"), ("SUM_sum", "UNI_share"), ("SUM_share", "UNI_share"),
                         ("OPT_off", "UNI_off"), ("SUM_off", "OPT_off"), ("OPT_sum", "OPT_off"), ("UNI_sum", "UNI_off"), ("UNI_share", "UNI_off")):
                v = paired(d, f"{sc}_{a}", f"{sc}_{b}", f)
                print(f"  {sc:6s} {name} {a} - {b}: {fmt(v)} p={v['p']:.4f}")
        em = {c: np.mean([EMERG(r) for r in d[f"{sc}_{c}"].values()]) * 100 for c in ("OPT_sum", "UNI_share", "UNI_sum", "SUM_sum", "OPT_share")}
        print(f"  {sc} emergency ticks %: " + " ".join(f"{k}={v:.2f}" for k, v in em.items())
              + f" | UNI_share/OPT_sum={em['UNI_share'] / em['OPT_sum']:.2f} UNI_sum/OPT_sum={em['UNI_sum'] / em['OPT_sum']:.2f}")
        for b in ("UNI_share", "UNI_sum", "SUM_sum"):
            both = [s for s in d[f"{sc}_OPT_sum"] if SAFE(d[f"{sc}_OPT_sum"][s]) and SAFE(d[f"{sc}_{b}"][s])]
            e = {c: {s: d[c][s] for s in both} for c in (f"{sc}_OPT_sum", f"{sc}_{b}")}
            print(f"  {sc} arrival time OPT_sum - {b} [s]: {fmt(paired(e, f'{sc}_OPT_sum', f'{sc}_{b}', lambda r: float(r['t_end_s']), 1.0))}")
            print(f"  {sc} emergency OPT_sum - {b} [% of ticks]: {fmt(paired(d, f'{sc}_OPT_sum', f'{sc}_{b}', EMERG))}")
    return d, out


def grid(name, tags, res=RES):
    d = load("f1_factorial.csv", name, res=res)
    for tag in tags:
        cells = [f"{c}{tag}" for c in ("OPT_sum", "UNI_share", "UNI_sum", "SUM_sum") if f"random_{c}{tag}" in d]
        print(f"\n--- {tag or '(released value)'}")
        sub = {k: {s: v for s, v in d[k].items() if s < 5300} for k in d}
        rates(sub, "random", cells)
        for nm, f in (("safe", SAFE), ("coll", COLL)):
            for h, a, b in PRIMARY:
                if a + tag in cells and b + tag in cells:
                    print(f"  {nm} {h} {a} - {b}: {fmt(paired(sub, f'random_{a}{tag}', f'random_{b}{tag}', f))}")


def f4(res=RES):
    """F4: new seeds, doubled time limit. Reading (a) counts arrivals within the F1 limit, (b) within the doubled one."""
    d = load("f4_long.csv", res=res)
    for tag, half in (("(a) limit of F1", True), ("(b) doubled limit", False)):
        for name, want in (("safe", "safe"), ("collision", "collision")):
            r = {}
            for sc, lim in (("fixed", 55.0), ("random", 60.0)):
                f = lambda q, lim=lim: q["outcome"] == want and (not half or float(q["t_end_s"]) <= lim)   # noqa: E731, B023
                print(f"{tag} {name} {sc}: " + ", ".join(f"{c} {100 * np.mean([f(q) for q in d[f'{sc}_{c}_long'].values()]):.1f}" for c in ("OPT_sum", "UNI_share", "UNI_sum")))
                for h, a, b in PRIMARY[:3]:
                    r[sc, h] = paired(d, f"{sc}_{a}_long", f"{sc}_{b}_long", f)
            for (k, v), p in zip(r.items(), holm([v["p"] for v in r.values()])):
                print(f"   {k[0]:6s} {k[1]}: {fmt(v, p)}")


if __name__ == "__main__":
    res = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else RES
    if sys.argv[1] == "f1":
        f1(res)
    elif sys.argv[1] == "f4":
        f4(res)
    elif sys.argv[1] == "f2":
        grid("f2_budget.csv", ["_eps0.02", "_eps0.05", ""], res)
    else:
        grid("f3_penalty.csv", ["_rho_scale0.1", "", "_rho_scale10.0"], res)
