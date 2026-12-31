"""E10: what produces the gain on random maps - allocation, fewer iterations, or a softer penalty? (see PROTOCOL.md)

UNI_short  UNI that may stop after 6 iterations, as every pass of IRA may
IRA_full   IRA whose passes run 26-64 iterations like UNI; equals UNI whenever there is nothing to reallocate
w0.1       risk hinge scaled by 0.1
Usage: python e10_confounds.py [workers]   (about 100 MB per worker)
"""
import sys

from runner import ROOT, Config, run


def C(name, mode, scenario, eps, **o):
    s = dict(scenario="random", n_obs=14, duration_s=60.0) if scenario == "random" else {}
    return Config(f"{scenario}/{name}@{eps:g}", mode=mode, options=tuple({"total_eps": eps, **o}.items()), **s)


CORE = [("UNI", "UNI", {}), ("UNI_short", "UNI", dict(min_iters=6)), ("IRA", "IRA", {}), ("IRA_full", "IRA", dict(iter_budget=256, min_iters=104))]
MORE = [("OPT", "OPT", {}), ("DIRECT_N", "DIRECT_N", {}), ("UNI_w0.1", "UNI", dict(risk_weight=0.1)), ("OPT_w0.1", "OPT", dict(risk_weight=0.1))]
CONFIGS = [C(n, m, "random", e, **o) for e in (0.02, 0.05, 0.10) for n, m, o in CORE + MORE] + [C(n, m, "fixed", e, **o) for e in (0.02, 0.10) for n, m, o in CORE]

if __name__ == "__main__":
    run(CONFIGS, range(3200, 3500), ROOT / "paper/results/e10_confounds.csv", workers=int(sys.argv[1]) if len(sys.argv) > 1 else 22)
