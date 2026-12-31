"""E7: random maps (one per seed), penalty weight x budget x mode (see PROTOCOL.md)."""
from runner import ROOT, Config, run

EPS = (0.01, 0.02, 0.05, 0.10, 0.20)


def C(mode, eps, w=1.0, **o):
    return Config(f"w{w:g}/{mode}@{eps:g}", mode=mode, scenario="random", n_obs=14, duration_s=60.0,
                  options=tuple({"total_eps": eps, "risk_weight": w, **o}.items()))


CONFIGS = [C(m, e, w) for w in (0.1, 1.0, 10.0) for m in ("OPT", "UNI") for e in EPS] + [C("IRA", e) for e in EPS]

if __name__ == "__main__":
    run(CONFIGS, range(2000, 2300), ROOT / "paper/results/e7_generality.csv")
