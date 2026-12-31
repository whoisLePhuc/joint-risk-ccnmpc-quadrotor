"""E5: why equivalent formulations behave differently in closed loop (see PROTOCOL.md)."""
from runner import ROOT, Config, run


def C(name, mode, eps=0.10, **o):
    return Config(name, mode=mode, options=tuple({"total_eps": eps, **o}.items()))


LONG = dict(iter_budget=256, min_iters=104)
CONFIGS = [
    C("OPT", "OPT"), C("OPT_V", "OPT", full_linesearch=1), C("DIRECT_N", "DIRECT_N"),
    C("IRA", "IRA"), C("UNI", "UNI"),
    C("OPT_long", "OPT", **LONG), C("IRA_long", "IRA", **LONG), C("UNI_long", "UNI", **LONG),
    C("OPT@0.02", "OPT", 0.02), C("UNI@0.02", "UNI", 0.02),
    C("OPT_nocore", "OPT", core_margin=0), C("UNI_nocore", "UNI", core_margin=0),
    C("OPT_nocore@0.02", "OPT", 0.02, core_margin=0), C("UNI_nocore@0.02", "UNI", 0.02, core_margin=0),
]

if __name__ == "__main__":
    run(CONFIGS, range(1400, 1700), ROOT / "paper/results/e5_mechanism.csv")
