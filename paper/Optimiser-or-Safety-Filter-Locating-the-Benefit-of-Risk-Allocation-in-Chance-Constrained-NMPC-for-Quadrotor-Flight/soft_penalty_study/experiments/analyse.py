"""Statistics for the paper. Usage: analyse.py e1|e2|e3|e4|e5|e7|e8|e9|pooled | summary <csv>"""
import sys

import numpy as np
import pandas as pd
from runner import ROOT
from scipy.stats import binomtest

RES = ROOT / "paper/results"


def wilson(k, n, z=1.96):
    p, d = k / n, 1 + z * z / n
    h = z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n)
    return (p + z * z / 2 / n - h) / d, (p + z * z / 2 / n + h) / d


def matrix(d, outcome):
    """seeds x configs indicator matrix"""
    return d.assign(v=(d.outcome == outcome).astype(int)).pivot(index="seed", columns="config", values="v")


def summary(d):
    rows = []
    for c, g in d.groupby("config", sort=False):
        n = len(g)
        r = {"config": c, "n": n}
        for o in ("safe", "collision", "timeout"):
            k = int((g.outcome == o).sum())
            lo, hi = wilson(k, n)
            r[o] = f"{100 * k / n:.1f} [{100 * lo:.1f},{100 * hi:.1f}]"
        s = g[g.outcome == "safe"]
        r |= {"t_safe": s.t_end_s.median(), "minclr": g.min_clearance_m.median(), "sum_risk": g.mean_sum_risk.median(),
              "over_eps%": 100 * g.frac_over_eps.mean(), "rmse_mm": 1e3 * g.track_rmse_m.median(),
              "ms": g.solve_mean_ms.mean(), "ms_max": g.solve_max_ms.max()}
        rows.append(r)
    return pd.DataFrame(rows)


def mcnemar(m, a, b):
    x, y = int(((m[a] == 1) & (m[b] == 0)).sum()), int(((m[a] == 0) & (m[b] == 1)).sum())
    return x, y, (binomtest(x, x + y).pvalue if x + y else 1.0)


def holm(ps):
    ps = np.asarray(ps); o = np.argsort(ps); m = len(ps); out = np.empty(m); run = 0.0
    for r, i in enumerate(o):
        run = max(run, min(1.0, (m - r) * ps[i])); out[i] = run
    return out


def curve_diff(sa, ca, sb, cb):
    """Mean of safe_a(c)-safe_b(c) over the shared collision range; also the range width."""
    lo, hi = max(ca.min(), cb.min()), min(ca.max(), cb.max())
    if hi <= lo:
        return np.nan, hi - lo
    g = np.linspace(lo, hi, 50)

    def f(c, s):
        o = np.lexsort((s, c)); return np.interp(g, c[o], s[o])
    return float(np.mean(f(ca, sa) - f(cb, sb))), hi - lo


def e1(path=RES / "e1_eps_sweep.csv", n_boot=2000):
    d = pd.read_csv(path)
    print(summary(d).round(3).to_string(index=False))
    S, C = matrix(d, "safe"), matrix(d, "collision")
    eps = sorted(d.eps.unique())
    rng = np.random.default_rng(0)
    for a, b in (("OPT", "UNI"), ("OPT", "IRA"), ("OPT", "DIRECT_N"), ("OPT", "DIRECT")):
        A, B = [f"{a}@{e:g}" for e in eps], [f"{b}@{e:g}" for e in eps]

        def est(ix):
            s, c = S.values[ix].mean(0), C.values[ix].mean(0)
            i = [S.columns.get_loc(x) for x in A]; j = [S.columns.get_loc(x) for x in B]
            return curve_diff(s[i], c[i], s[j], c[j])
        n = len(S)
        D, w = est(np.arange(n))
        bs = np.array([est(rng.integers(0, n, n)) for _ in range(n_boot)])
        ok = bs[:, 1] >= 0.02
        ci = np.nanpercentile(bs[:, 0], [2.5, 97.5]) if np.isfinite(bs[:, 0]).any() else (np.nan, np.nan)
        print(f"\n{a} vs {b}: D={100 * D:.1f} pts, 95% CI [{100 * ci[0]:.1f}, {100 * ci[1]:.1f}], "
              f"overlap {100 * w:.1f} pts, identifiable resamples {100 * ok.mean():.0f}%")
        for name, m in (("safe", S), ("collision", C)):
            t = [mcnemar(m, x, y) for x, y in zip(A, B)]
            h = holm([q[2] for q in t])
            print(f"  {name:9s} " + "  ".join(f"eps={e:g}: +{q[0]}/-{q[1]} p={q[2]:.3g} (Holm {hh:.3g})" for e, q, hh in zip(eps, t, h)))
    return d


def compare(d, pairs, outcomes=("safe", "collision")):
    """Paired differences a-b in points: 95% bootstrap CI over seeds, exact McNemar, Holm within each outcome."""
    rng = np.random.default_rng(0)
    rows = []
    for o in outcomes:
        m = matrix(d, o)
        ix = rng.integers(0, len(m), (4000, len(m)))
        t = [mcnemar(m, a, b) for a, b in pairs]
        for (a, b), (x, y, p), h in zip(pairs, t, holm([q[2] for q in t])):
            v = 100 * (m[a] - m[b]).to_numpy()
            lo, hi = np.percentile(v[ix].mean(1), [2.5, 97.5])
            rows.append({"outcome": o, "a": a, "b": b, "diff": v.mean(), "lo": lo, "hi": hi, "+": x, "-": y, "p": p, "holm": h})
    return pd.DataFrame(rows)


def interaction(d, a1, a0, b1, b0, outcome="collision"):
    """(a1-a0)-(b1-b0) in points with a bootstrap CI over seeds."""
    m = matrix(d, outcome)
    v = 100 * ((m[a1] - m[a0]) - (m[b1] - m[b0])).to_numpy()
    ix = np.random.default_rng(0).integers(0, len(v), (4000, len(v)))
    return v.mean(), *np.percentile(v[ix].mean(1), [2.5, 97.5])


def show(name, t):
    print(f"\n{name}\n" + t.round(4).to_string(index=False))


def e5():
    d = pd.read_csv(RES / "e5_mechanism.csv")
    show("H1", compare(d, [("OPT_V", "OPT"), ("OPT_V", "DIRECT_N"), ("DIRECT_N", "OPT")]))
    show("H2", compare(d, [("OPT", "UNI"), ("OPT", "IRA"), ("OPT_long", "UNI_long"), ("OPT_long", "IRA_long"),
                           ("OPT_long", "OPT"), ("UNI_long", "UNI"), ("IRA_long", "IRA")]))
    for m in ("OPT", "UNI"):
        r = interaction(d, f"{m}_nocore", f"{m}_nocore@0.02", m, f"{m}@0.02")
        print(f"H3 {m}: extra eps effect on collisions without the core margin {r[0]:.1f} [{r[1]:.1f}, {r[2]:.1f}]")
    show("eps effect", compare(d, [("OPT", "OPT@0.02"), ("UNI", "UNI@0.02"), ("OPT_nocore", "OPT_nocore@0.02"), ("UNI_nocore", "UNI_nocore@0.02")]))


def e2():
    d = pd.read_csv(RES / "e2_density.csv")
    show("density", compare(d, [(f"n{n}/OPT@{e}", f"n{n}/{b}@{e}") for b in ("UNI", "IRA") for e in ("0.02", "0.1") for n in (8, 12, 16, 20)]))


def e3():
    d = pd.read_csv(RES / "e3_ablation.csv")
    F, L = ("iakf", "R3mm", "R50mm"), ("nominal", "high")
    show("SMC on - off", compare(d, [(f"{v}/{f}/smc", f"{v}/{f}/nosmc") for v in L for f in F]))
    show("IAKF - fixed R", compare(d, [(f"{v}/iakf/{s}", f"{v}/{f}/{s}") for v in L for s in ("smc", "nosmc") for f in F[1:]]))


def e4():
    d = pd.read_csv(RES / "e4_solver.csv")
    print(len(d), "instances;", d.status.value_counts().to_dict(), "; max cost_check_rel", d.cost_check_rel.max())
    print("IPOPT own value / rolled-out value:", (d.J_ipopt_own / d.J_ipopt).describe(percentiles=[.01, .05, .5]).round(4).to_dict())
    bind = d.sum_delta >= 0.099
    r = []
    for c in [c[2:] for c in d if c.startswith("J_") and c != "J_ipopt_own"]:
        g = 100 * (d[f"J_{c}"] / d.J_ipopt - 1)
        r.append({"solver": c, "gap_med": g.median(), "gap_p25": g.quantile(.25), "gap_p75": g.quantile(.75),
                  "gap_bind": g[bind].median(), "ipopt_lower%": 100 * (g > 0).mean(), "ms_med": d[f"ms_{c}"].median(),
                  "ms_p95": d[f"ms_{c}"].quantile(.95), "it_med": d[f"it_{c}"].median()})
    print("budget binding:", int(bind.sum()))
    print(pd.DataFrame(r).round(3).to_string(index=False))
    for a, b in (("optv1000", "directn1000"), ("opt1000", "directn1000")):
        print(a, b, "median |rel diff| %", (100 * (d[f"J_{a}"] / d[f"J_{b}"] - 1).abs()).median())


def e7(n_boot=4000):
    d = pd.read_csv(RES / "e7_generality.csv")
    print(summary(d).round(3).to_string(index=False))
    S, C = matrix(d, "safe"), matrix(d, "collision")
    eps, n = sorted(d.eps.unique()), len(S)
    ix = np.random.default_rng(0).integers(0, n, (n_boot, n))

    def D(a, b, rows):
        i, j = [S.columns.get_loc(f"{a}@{e:g}") for e in eps], [S.columns.get_loc(f"{b}@{e:g}") for e in eps]
        s, c = S.values[rows].mean(0), C.values[rows].mean(0)
        return curve_diff(s[i], c[i], s[j], c[j])
    B = {}
    for a, b in [(f"w{w}/OPT", f"w{w}/UNI") for w in ("0.1", "1", "10")] + [("w1/OPT", "w1/IRA"), ("w1/IRA", "w1/UNI")]:
        est, bs = D(a, b, np.arange(n)), np.array([D(a, b, r) for r in ix])
        B[a, b] = bs[:, 0]
        q = 100 * np.nanpercentile(bs[:, 0], [2.5, 97.5, 5, 95])
        print(f"{a} - {b}: D={100 * est[0]:.1f}, 95% CI [{q[0]:.1f}, {q[1]:.1f}], 90% CI [{q[2]:.1f}, {q[3]:.1f}], "
              f"overlap {100 * est[1]:.1f} pts, identifiable {100 * (bs[:, 1] >= 0.02).mean():.0f}%")
    x = 100 * (B["w10/OPT", "w10/UNI"] - B["w0.1/OPT", "w0.1/UNI"])
    print("H5: D(w10) - D(w0.1) =", round(float(np.nanmean(x)), 1), np.nanpercentile(x, [2.5, 97.5]).round(1))
    for w in ("0.1", "1", "10"):
        show(f"weight {w}", compare(d, [(f"w{w}/OPT@{e:g}", f"w{w}/UNI@{e:g}") for e in eps]))
    show("IRA - UNI, weight 1", compare(d, [(f"w1/IRA@{e:g}", f"w1/UNI@{e:g}") for e in eps]))


def e8():
    d = pd.read_csv(RES / "e8_converged.csv")
    print(summary(d).round(3).to_string(index=False))
    show("H6: OPT - UNI", compare(d, [(f"{k}/OPT@{e}", f"{k}/UNI@{e}") for k in ("ipopt", "rt") for e in ("0.02", "0.1")], ("safe", "collision", "timeout")))
    show("IPOPT - real time", compare(d, [(f"ipopt/{m}@{e}", f"rt/{m}@{e}") for m in ("OPT", "UNI") for e in ("0.02", "0.1")], ("safe", "collision", "timeout")))
    for o in ("safe", "collision"):
        for e in ("0.02", "0.1"):
            print(f"interaction {o} eps={e}: (OPT-UNI)|ipopt - (OPT-UNI)|rt =", np.round(interaction(d, f"ipopt/OPT@{e}", f"ipopt/UNI@{e}", f"rt/OPT@{e}", f"rt/UNI@{e}", o), 1))


def e9():
    d = pd.read_csv(RES / "e9_replication.csv")
    print(summary(d).round(3).to_string(index=False))
    show("H1r (confirmatory: first collision row, unadjusted p)", compare(d, [("OPT_V", "OPT")]))
    show("descriptive", compare(d, [("OPT_V_free", "OPT_V"), ("OPT_V_free", "UNI"), ("DIRECT_N", "OPT_V_free"), ("OPT", "UNI"), ("OPT_V", "UNI")]))


def average(d, a, b, outcome, eps, n_boot=10000):
    """Mean over budgets of the paired difference a - b (points): estimate, 95 % CI, 90 % CI, sign-flip p."""
    m, r = matrix(d, outcome), np.random.default_rng(0)
    v = 100 * np.mean([m[f"{a}@{e}"] - m[f"{b}@{e}"] for e in eps], axis=0)
    bs = v[r.integers(0, len(v), (n_boot, len(v)))].mean(1)
    null = (r.choice([-1.0, 1.0], (n_boot, len(v))) * v).mean(1)
    p = (1 + (np.abs(null) >= abs(v.mean()) - 1e-12).sum()) / (n_boot + 1)
    return [v.mean(), *np.percentile(bs, [2.5, 97.5, 5, 95]), p]


def e10():
    d = pd.read_csv(RES / "e10_confounds.csv")
    print(summary(d).round(3).to_string(index=False))
    E, cols = ("0.02", "0.05", "0.1"), ["diff", "lo95", "hi95", "lo90", "hi90", "p"]
    for o in ("safe", "collision"):
        t = pd.DataFrame([average(d, f"random/{a}", "random/UNI", o, E) for a in ("OPT", "DIRECT_N", "IRA_full", "UNI_short")], columns=cols, index=["H7 OPT", "H8 DIRECT_N", "H9 IRA_full", "H10 UNI_short"])
        t["holm"] = holm(t.p.to_numpy())
        print(f"\nprimary family, minus UNI, {o}\n", t.round(4).to_string())
    more = [("OPT", "UNI_w0.1"), ("OPT_w0.1", "UNI_w0.1"), ("OPT", "DIRECT_N"), ("OPT", "IRA_full"), ("IRA", "UNI"), ("IRA", "UNI_short"), ("IRA_full", "UNI_short")]
    for sc, ps, e in (("random", more, E), ("fixed", [("IRA", "UNI"), ("IRA_full", "UNI"), ("UNI_short", "UNI"), ("IRA", "UNI_short")], ("0.02", "0.1"))):
        for o in ("safe", "collision"):
            print(f"\n{sc}, {o} (first random row is H11)\n", pd.DataFrame([average(d, f"{sc}/{a}", f"{sc}/{b}", o, e) for a, b in ps], columns=cols, index=[f"{a} - {b}" for a, b in ps]).round(4).to_string())


def e11():
    d = pd.concat([pd.read_csv(RES / "e10_confounds.csv"), pd.read_csv(RES / "e11_long_uniform.csv")])
    print(summary(d[d.config.str.contains("UNI_long")]).round(3).to_string(index=False))
    for o in ("safe", "collision"):
        for a, b in (("IRA_full", "UNI_long"), ("UNI_long", "UNI"), ("OPT", "UNI_long")):
            print(f"{o:10s}{a} - {b}", np.round(average(d, f"random/{a}", f"random/{b}", o, ("0.02", "0.05", "0.1")), 4))


def e12():
    d = pd.concat([pd.read_csv(RES / "e10_confounds.csv"), pd.read_csv(RES / "e12_mechanism_weights.csv")])
    print(summary(d[d.config.str.contains("_w0|/DIRECT|/OPT@|random/UNI@|fixed12")]).round(3).to_string(index=False))
    E, cols, ps = ("0.02", "0.05", "0.1"), ["diff", "lo95", "hi95", "lo90", "hi90", "p"], []
    even = np.sort(d.seed.unique()) % 2 == 0
    M = {o: matrix(d, o) for o in ("safe", "collision")}
    mean = lambda o, m: 100 * np.mean([np.asarray(M[o][f"random/{m}@{e}"], float) for e in E], axis=0)       # one value per seed

    def tuned(mode, weights):
        names = [mode if w == "1" else f"{mode}_w{w}" for w in weights]
        out, pick = {o: np.zeros(len(even)) for o in M}, []
        for half in (even, ~even):
            best = max(names, key=lambda n: (mean("safe", n)[half].mean(), -mean("collision", n)[half].mean()))
            pick.append(best)
            for o in M:
                out[o][~half] = mean(o, best)[~half]
        print("chosen on even / odd seeds:", *pick)
        return out

    def contrast(v, n_boot=10000):
        r = np.random.default_rng(0)
        bs = v[r.integers(0, len(v), (n_boot, len(v)))].mean(1)
        null = (r.choice([-1.0, 1.0], (n_boot, len(v))) * v).mean(1)
        return [v.mean(), *np.percentile(bs, [2.5, 97.5, 5, 95]), (1 + (np.abs(null) >= abs(v.mean()) - 1e-12).sum()) / (n_boot + 1)]

    T = {m: tuned(m, w) for m, w in (("OPT", ("1", "0.1", "0.03", "0.01")), ("UNI", ("1", "0.1", "0.03", "0.01")), ("DIRECT_N", ("1", "0.1", "0.03")))}
    for o in M:
        t = pd.DataFrame([contrast(mean(o, "DIRECT") - mean(o, "UNI")), contrast(T["OPT"][o] - T["UNI"][o]), contrast(T["OPT"][o] - T["DIRECT_N"][o])], columns=cols,
                         index=["H12 DIRECT - UNI", "H13 tuned OPT - UNI", "H14 tuned OPT - DIRECT_N"])
        t["holm"] = holm(t.p.to_numpy())
        print(f"\n{o}\n", t.round(4).to_string())
    for o in M:
        print(f"\nfixed map, 12 obstacles, {o} (first row is H15)\n", pd.DataFrame([average(d, f"fixed12/{a}", f"fixed12/{b}", o, ("0.02", "0.1")) for a, b in (("IRA_full", "UNI"), ("UNI_short", "UNI"), ("IRA_full", "UNI_short"))],
              columns=cols, index=["IRA_full - UNI", "UNI_short - UNI", "IRA_full - UNI_short"]).round(4).to_string())
        print("\nweights, descriptive,", o, "\n", pd.DataFrame([average(d, f"random/{a}", f"random/{b}", o, E) for a, b in DESC], columns=cols, index=[f"{a} - {b}" for a, b in DESC]).round(4).to_string())


DESC = [("OPT_w0.1", "DIRECT_N_w0.1"), ("OPT_w0.03", "UNI_w0.03"), ("OPT_w0.01", "UNI_w0.01"), ("OPT_w0.03", "DIRECT_N_w0.03"), ("DIRECT_w0.1", "UNI_w0.1"), ("DIRECT", "DIRECT_N"), ("DIRECT", "OPT")]


def pooled():
    """Post hoc, not pre-registered: OPT/IRA/UNI at n=20 over the disjoint seeds of E1, E2 and E5."""
    f = []
    for name, fmt in (("e1_eps_sweep", "{}@{}"), ("e2_density", "n20/{}@{}"), ("e5_mechanism", None)):
        d = pd.read_csv(RES / f"{name}.csv")
        for m in ("OPT", "UNI", "IRA"):
            for e in ("0.02", "0.1"):
                key = fmt.format(m, e) if fmt else (m if e == "0.1" else f"{m}@{e}")
                f.append(d[d.config == key].assign(config=f"{m}@{e}"))
    d = pd.concat(f)
    show("pooled n=20, eps=0.10 (900 seeds)", compare(d[d.eps == 0.1], [("OPT@0.1", "UNI@0.1"), ("OPT@0.1", "IRA@0.1"), ("IRA@0.1", "UNI@0.1")]))
    show("pooled n=20, eps=0.02 (900 seeds)", compare(d[(d.eps == 0.02) & (d["mode"] != "IRA")], [("OPT@0.02", "UNI@0.02")]))


if __name__ == "__main__":
    pd.set_option("display.width", 250, "display.max_columns", 40)
    if sys.argv[1] in ("e1", "e2", "e3", "e4", "e5", "e7", "e8", "e9", "e10", "e11", "e12", "pooled"):
        globals()[sys.argv[1]]()
    else:
        print(summary(pd.read_csv(sys.argv[2])).round(3).to_string(index=False))
