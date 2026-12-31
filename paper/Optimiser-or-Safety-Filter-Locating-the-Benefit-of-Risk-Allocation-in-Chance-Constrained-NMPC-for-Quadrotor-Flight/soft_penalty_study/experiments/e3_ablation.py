"""E3: obstacle-filter R and SMC ablation with disturbances that really act on the vehicle."""
import sys
from runner import ROOT, Config, run

FILTERS = {"iakf": 0.0, "R3mm": 0.003, "R50mm": 0.05}   # true measurement std is 50 mm
LEVELS = {"nominal": dict(wind_std=0.35), "high": dict(wind_std=0.70, torque_std=1.5e-4)}


def configs(eps: float, n_obs: int):
    return [
        Config(f"{lv}/{f}/{'smc' if smc else 'nosmc'}", options=(("kf_fixed_r_std", r), ("total_eps", eps)),
               smc=smc, n_obs=n_obs, **kw)
        for lv, kw in LEVELS.items() for f, r in FILTERS.items() for smc in (True, False)
    ]


if __name__ == "__main__":
    eps, n_obs = float(sys.argv[1]), int(sys.argv[2])
    run(configs(eps, n_obs), range(1000, 1300), ROOT / "paper/results/e3_ablation.csv")
