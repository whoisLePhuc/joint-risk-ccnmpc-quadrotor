import sys
from runner import MODES, ROOT, Config, run

EPS = (0.01, 0.02, 0.05, 0.10, 0.20)
CONFIGS = [Config(f"{m}@{e:g}", mode=m, options=(("total_eps", e),)) for e in EPS for m in MODES]

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    run(CONFIGS, range(400, 400 + n), ROOT / "paper/results" / ("e1_eps_sweep.csv" if n == 300 else f"smoke_{n}.csv"))
