"""Post hoc robustness checks added after the last review (not pre-registered): tuning by random halves, pooled fixed map, IPOPT averages."""
import numpy as np
import pandas as pd
from analyse import RES, average, matrix

R = lambda n: pd.read_csv(RES / f"{n}.csv")
E3, E2, E5 = ("0.02", "0.05", "0.1"), ("0.02", "0.1"), ("0.01", "0.02", "0.05", "0.1", "0.2")
f = lambda v: "%+.2f [%.2f, %.2f] p=%.4f" % (v[0], v[1], v[2], v[5])


def ci(v, n=10000):
    r = np.random.default_rng(0)
    null = (r.choice([-1.0, 1.0], (n, len(v))) * v).mean(1)
    return [v.mean(), *np.percentile(v[r.integers(0, len(v), (n, len(v)))].mean(1), [2.5, 97.5]), 0, 0, (1 + (abs(null) >= abs(v.mean()) - 1e-12).sum()) / (n + 1)]


d = pd.concat([R("e10_confounds"), R("e12_mechanism_weights")])
M = {o: matrix(d, o) for o in ("safe", "collision")}
mean = lambda o, m: 100 * np.mean([np.asarray(M[o][f"random/{m}@{e}"], float) for e in E3], axis=0)
W = {m: [m if w == "1" else f"{m}_w{w}" for w in ws] for m, ws in (("OPT", ("1", "0.1", "0.03", "0.01")), ("UNI", ("1", "0.1", "0.03", "0.01")), ("DIRECT_N", ("1", "0.1", "0.03")))}
Y = {m: np.array([mean("safe", n) for n in W[m]]) for m in W}
C = {m: np.array([mean("collision", n) for n in W[m]]) for m in W}
for m in W:
    print(m, dict(zip(W[m], Y[m].mean(1).round(2))))


def split(h):
    out = {}
    for m in W:
        v = np.zeros(300)
        for a in (h, ~h):
            k = max(range(len(W[m])), key=lambda i: (Y[m][i][a].mean(), -C[m][i][a].mean()))
            v[~a] = Y[m][k][~a]
        out[m] = v
    return out


t = split(np.arange(300) % 2 == 0)
print("even/odd OPT-UNI", (t["OPT"] - t["UNI"]).mean().round(2), "OPT-DIRECT_N", (t["OPT"] - t["DIRECT_N"]).mean().round(2))
r, q = np.random.default_rng(1), []
for _ in range(4000):
    h = np.zeros(300, bool); h[r.permutation(300)[:150]] = True
    t = split(h); q.append([(t["OPT"] - t["UNI"]).mean(), (t["OPT"] - t["DIRECT_N"]).mean(), (t["DIRECT_N"] - t["UNI"]).mean()])
q = np.array(q)
print("random halves: mean", q.mean(0).round(2), "5/50/95 %", np.percentile(q, [5, 50, 95], axis=0).round(2).tolist(), "share of OPT-UNI <= 1.56:", (q[:, 0] <= 1.5556).mean().round(3))
for k in (2, 5, 10, 20, 300):   # k-fold: the weight is chosen on the other folds
    res = []
    for _ in range(1 if k == 300 else 1000):
        fold, t = r.permutation(300) % k, {}
        for m in W:
            sy, sc, v = Y[m].sum(1), C[m].sum(1), np.zeros(300)
            for i in range(k):
                a = fold == i
                v[a] = Y[m][max(range(len(W[m])), key=lambda j: (round(sy[j] - Y[m][j][a].sum(), 6), -(sc[j] - C[m][j][a].sum())))][a]
            t[m] = v.mean()
        res.append([t["OPT"] - t["UNI"], t["OPT"] - t["DIRECT_N"]])
    print(f"{k}-fold: mean OPT-UNI, OPT-DIRECT_N", np.mean(res, axis=0).round(2))
for a, b in (("OPT_w0.1", "UNI_w0.03"), ("OPT_w0.03", "UNI_w0.03"), ("DIRECT_N_w0.1", "UNI_w0.03"), ("DIRECT", "OPT")):
    print(a, "-", b, {o: f(ci(mean(o, a) - mean(o, b))) for o in M})
e7 = R("e7_generality")
print("E7 safe by weight, OPT", {w: round(100 * (e7[e7.config.str.startswith(f"w{w}/OPT")].outcome == "safe").mean(), 1) for w in ("0.1", "1", "10")})

F = [R("e1_eps_sweep").query("config in ('OPT@0.1','UNI@0.1')").assign(config=lambda x: x["mode"]), R("e2_density").query("config in ('n20/OPT@0.1','n20/UNI@0.1')").assign(config=lambda x: x["mode"]),
     R("e5_mechanism").query("config in ('OPT','UNI')"), R("e9_replication").query("config in ('OPT','UNI')")]
F = pd.concat(F).assign(config=lambda x: x.config + "@0.1")
print("fixed map, 20 obstacles, eps 0.10, seeds", F.seed.nunique(), {o: f(average(F, "OPT", "UNI", o, ("0.1",))) for o in ("safe", "collision")})

e = R("e8_converged")
for o in ("safe", "collision"):
    m = matrix(e, o); g = lambda k: 100 * np.mean([m[f"{k}/OPT@{x}"] - m[f"{k}/UNI@{x}"] for x in E2], axis=0)
    print("E8", o, "ipopt", f(ci(g("ipopt"))), "| rt", f(ci(g("rt"))), "| interaction", f(ci(g("ipopt") - g("rt"))))
