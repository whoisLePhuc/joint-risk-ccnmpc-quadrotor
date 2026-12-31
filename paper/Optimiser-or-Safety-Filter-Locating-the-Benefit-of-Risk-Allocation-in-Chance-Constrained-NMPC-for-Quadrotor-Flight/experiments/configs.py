"""Configurations of F1-F4. Run one of them: python configs.py f1 [workers]"""
import pathlib
import sys
from dataclasses import replace

from runner import Config, run

OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
SCENE = {"fixed": dict(scenario="narrow", n_obs=20, duration_s=55.0), "random": dict(scenario="random", n_obs=14, duration_s=60.0)}


def cell(scene, mode, test, **kw):
    tag = "".join(f"_{k}{v}" for k, v in kw.items())
    return Config(f"{scene}_{mode}_{test}{tag}", mode=mode, filter=test, **SCENE[scene], **kw)


MAIN = [("OPT", "sum"), ("UNI", "share"), ("UNI", "sum"), ("SUM", "sum"), ("OPT", "share")]
EXTRA = [("SUM", "share"), ("OPT", "off"), ("UNI", "off"), ("SUM", "off")]
RUNS = {
    "f1": ("f1_factorial.csv", [cell(s, m, t) for s in SCENE for m, t in MAIN], range(5000, 5600)),
    "f1x": ("f1_extra_cells.csv", [cell(s, m, t) for s in SCENE for m, t in EXTRA], range(5000, 5300)),
    "f2": ("f2_budget.csv", [cell("random", m, t, eps=e) for e in (0.02, 0.05) for m, t in MAIN[:4]], range(5000, 5300)),
    "f3": ("f3_penalty.csv", [cell("random", m, "sum", rho_scale=r) for r in (0.1, 10.0) for m in ("OPT", "UNI", "SUM")], range(5000, 5300)),
    "f4": ("f4_long.csv", [replace(cell(s, m, t), name=f"{s}_{m}_{t}_long", duration_s=2 * SCENE[s]["duration_s"]) for s in SCENE for m, t in MAIN[:3]], range(6000, 6300)),
}

if __name__ == "__main__":
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    for key in sys.argv[1].split(","):
        name, configs, seeds = RUNS[key]
        run(configs, seeds, OUT / name, workers=workers)
