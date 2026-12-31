"""E11: UNI with the total iteration limits of IRA_full, on the seeds of E10 (see PROTOCOL.md). Usage: python e11_long_uniform.py [workers]"""
import sys

from e10_confounds import C
from runner import ROOT, run

CONFIGS = [C("UNI_long", "UNI", "random", e, iter_budget=256, min_iters=104) for e in (0.02, 0.05, 0.10)]

if __name__ == "__main__":
    run(CONFIGS, range(3200, 3500), ROOT / "paper/results/e11_long_uniform.csv", workers=int(sys.argv[1]) if len(sys.argv) > 1 else 22)
