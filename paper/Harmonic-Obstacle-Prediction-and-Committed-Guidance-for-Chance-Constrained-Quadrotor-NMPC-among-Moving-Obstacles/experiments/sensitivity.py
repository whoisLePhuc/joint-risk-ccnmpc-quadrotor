"""How the on-time contrasts depend on the time limit (planned after the runs, descriptive).  python sensitivity.py"""
import numpy as np
from analyse import load

LIMIT = {"fixed": 55.0, "random": 60.0}


def diff(a, b, limit, boot=4000):
    seeds = sorted(set(a) & set(b))
    on = lambda r: r["outcome"] == "safe" and float(r["t_end_s"]) <= limit + 1e-9
    d = np.array([on(a[s]) - on(b[s]) for s in seeds], float) * 100
    m = np.random.default_rng(1).choice(d, (boot, len(d))).mean(1)
    return d.mean(), *np.percentile(m, [2.5, 97.5])


if __name__ == "__main__":
    d1, d4 = load("d1_main.csv"), load("d4_blocks.csv")
    d1.update(load("d3_share.csv"))
    print("columns: limit - 10 s | limit | limit + 10 s")
    for sc, lim in LIMIT.items():
        for a, b in (("UNI_sum_G", "UNI_sum"), ("UNI_sum_G", "OPT_sum"), ("OPT_sum_G", "UNI_sum_G"), ("UNI_sum_G", "UNI_share_G")):
            print(f"{sc:7s} {a} - {b:11s}", " | ".join("%+5.1f [%5.1f,%5.1f]" % diff(d1[f"{sc}_{a}"], d1[f"{sc}_{b}"], lim + e) for e in (-10, 0, 10)))
        for c in ("release", "no_commit", "keep", "no_guide", "no_ekf", "no_smc", "no_filter", "plain"):
            print(f"{sc:7s} full - {c:10s}", " | ".join("%+5.1f [%5.1f,%5.1f]" % diff(d4[f"{sc}_full"], d4[f"{sc}_{c}"], lim + e) for e in (-10, 0, 10)))
