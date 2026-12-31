"""Configurations of D1-D7. Usage: python configs.py d1,d2,d3,d4,d5,d6,d7 [workers]"""
import pathlib
import sys

from runner import Config, run

OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
G = dict(guide_hold_s=4.0, guide_switch=True)
CELLS = {"OPT_sum": dict(mode="OPT"), "UNI_sum": dict(mode="UNI"), "UNI_sum_G": dict(mode="UNI", **G), "OPT_sum_G": dict(mode="OPT", **G)}
FIXED = dict(scenario="narrow", n_obs=20, duration_s=110.0)


def rnd(n):
    return dict(scenario="random", n_obs=n, duration_s=120.0)


def cells(tag, scene, names):
    return [Config(f"{tag}_{c}", filter="sum", **scene, **CELLS[c]) for c in names]


def share(tag, scene):
    return [Config(f"{tag}_UNI_share{g}", mode="UNI", filter="share", **scene, **k) for g, k in (("", {}), ("_G", G))]


# D4: the design "full" with one block removed or replaced; "plain" is a chance-constrained NMPC alone
A = dict(mode="UNI", filter="sum", **G)
BLOCKS = {
    "full": A,
    "no_ekf": {**A, "pred": "cv"},
    "no_smc": {**A, "smc": False},
    "no_filter": {**A, "filter": "off"},
    "no_guide": {**A, "guide_off": True},
    "keep": dict(mode="UNI", filter="sum", guide_keep=0.05),
    "no_commit": dict(mode="UNI", filter="sum"),
    "plain": dict(mode="UNI", filter="off", pred="cv", smc=False, guide_off=True),
    "release": dict(mode="OPT", filter="sum"),
    "no_ekf_no_filter": {**A, "pred": "cv", "filter": "off"},
    "no_guide_no_filter": {**A, "guide_off": True, "filter": "off"},
    "hold_only": dict(mode="UNI", filter="sum", guide_hold_s=4.0),
    "no_smc_no_commit": dict(mode="UNI", filter="sum", smc=False),
}


def blocks(tag, scene, names, **k):
    return [Config(f"{tag}_{c}", **scene, **BLOCKS[c], **k) for c in names]


RUNS = {
    "d1": ("d1_main.csv", cells("fixed", FIXED, CELLS) + cells("random", rnd(14), CELLS), range(7000, 7600)),
    "d2": ("d2_density.csv", [c for n in (10, 18) for c in cells(f"random{n}", rnd(n), list(CELLS)[:3])], range(7000, 7300)),
    "d3": ("d3_share.csv", share("fixed", FIXED) + share("random", rnd(14)), range(7000, 7600)),
    "d4": ("d4_blocks.csv", blocks("fixed", FIXED, list(BLOCKS)[:9]) + blocks("random", rnd(14), list(BLOCKS)[:9]), range(8000, 8400)),
    "d5": ("d5_stopgo.csv", blocks("fixed", FIXED, ("full", "no_ekf"), motion="stopgo") + blocks("random", rnd(14), ("full", "no_ekf"), motion="stopgo"), range(8000, 8400)),
    "d6": ("d6_backup.csv", blocks("fixed", FIXED, list(BLOCKS)[9:11]) + blocks("random", rnd(14), list(BLOCKS)[9:11]), range(8000, 8400)),
    "d7": ("d7_rule.csv", blocks("fixed", FIXED, list(BLOCKS)[11:]) + blocks("random", rnd(14), list(BLOCKS)[11:]), range(8000, 8400)),
}

if __name__ == "__main__":
    for key in sys.argv[1].split(","):
        name, configs, seeds = RUNS[key]
        run(configs, seeds, OUT / name, workers=int(sys.argv[2]) if len(sys.argv) > 2 else 16)
