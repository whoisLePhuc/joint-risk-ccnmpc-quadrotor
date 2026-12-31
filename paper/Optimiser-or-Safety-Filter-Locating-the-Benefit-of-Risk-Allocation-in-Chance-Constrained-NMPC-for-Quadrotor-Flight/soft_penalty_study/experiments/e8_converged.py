"""E8: does allocation help once every NLP is solved to a local optimum? Same kind of maps as E7, new seeds.

rt     built-in projected gradient, 26-64 iterations
ipopt  every NLP is solved by IPOPT (about 0.2 s, not real time) from the same start point
"""
import sys

from runner import ROOT, Config, run

EPS = (0.02, 0.10)
CONFIGS = [Config(f"{k}/{m}@{e:g}", mode=m, scenario="random", n_obs=14, duration_s=60.0, solver=s, options=(("total_eps", e),))
           for k, s in (("rt", "spg"), ("ipopt", "ipopt")) for m in ("OPT", "UNI") for e in EPS]

if __name__ == "__main__":
    run(CONFIGS, range(2300, 2600), ROOT / "paper/results/e8_converged.csv", workers=int(sys.argv[1]) if len(sys.argv) > 1 else 10, chunksize=1)   # about 250 MB per worker
