"""E12: is freedom on B enough, tuned weights, and the iteration control at 12 obstacles (see PROTOCOL.md). Usage: python e12_mechanism_weights.py [workers]"""
import sys

from e10_confounds import C
from runner import ROOT, Config, run

RANDOM = [("DIRECT", "DIRECT", 1), ("DIRECT_w0.1", "DIRECT", 0.1), ("DIRECT_N_w0.1", "DIRECT_N", 0.1), ("DIRECT_N_w0.03", "DIRECT_N", 0.03),
          ("OPT_w0.03", "OPT", 0.03), ("OPT_w0.01", "OPT", 0.01), ("UNI_w0.03", "UNI", 0.03), ("UNI_w0.01", "UNI", 0.01)]
FIXED = [("UNI", "UNI", {}), ("UNI_short", "UNI", dict(min_iters=6)), ("IRA_full", "IRA", dict(iter_budget=256, min_iters=104))]
CONFIGS = [C(n, m, "random", e, risk_weight=w) for e in (0.02, 0.05, 0.10) for n, m, w in RANDOM] \
    + [Config(f"fixed12/{n}@{e:g}", mode=m, n_obs=12, options=tuple({"total_eps": e, **o}.items())) for e in (0.02, 0.10) for n, m, o in FIXED]

if __name__ == "__main__":
    run(CONFIGS, range(3200, 3500), ROOT / "paper/results/e12_mechanism_weights.csv", workers=int(sys.argv[1]) if len(sys.argv) > 1 else 22)
