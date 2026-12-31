"""E2: obstacle density. The budgets come from E1 and are passed on the command line."""
import sys
from runner import ROOT, Config, run

if __name__ == "__main__":
    eps_list = [float(v) for v in sys.argv[1].split(",")]
    cfg = [Config(f"n{n}/{m}@{e:g}", mode=m, n_obs=n, options=(("total_eps", e),))
           for n in (8, 12, 16, 20) for e in eps_list for m in ("OPT", "UNI", "IRA")]
    run(cfg, range(700, 1000), ROOT / "paper/results/e2_density.csv")
