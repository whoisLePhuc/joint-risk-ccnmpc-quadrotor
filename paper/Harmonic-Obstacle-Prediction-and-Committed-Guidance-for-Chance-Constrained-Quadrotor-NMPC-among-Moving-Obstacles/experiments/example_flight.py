"""Trajectories of one random map for the example figure: the first D4 seed in which the release fails to arrive in 120 s and the design arrives within 60 s."""
import csv

from analyse import RES, load, within
from configs import blocks, rnd
from runner import get, run_episode

d = load("d4_blocks.csv")
seed = next(s for s in sorted(d["random_full"]) if d["random_release"][s]["outcome"] == "timeout" and within(60.0)(d["random_full"][s]))
rows = []
for c in blocks("random", rnd(14), ("release", "full")):
    log = []
    r = run_episode(c, seed, on_step=lambda k, t, x, o, ctrl, L: log.append([round(t, 2), *(round(float(v), 4) for v in x[:3]), round(get(L, ctrl, "guide_x"), 3), int(get(L, ctrl, "gate_action"))]))
    ref = d[c.name][seed]
    assert r["outcome"] == ref["outcome"] and abs(r["path_m"] - float(ref["path_m"])) < 1e-3
    rows += [[seed, c.name, r["outcome"], *q] for q in log]
    print(seed, c.name, r["outcome"], r["t_end_s"])
with open(RES / "example_flight.csv", "w", newline="", encoding="utf-8") as f:
    csv.writer(f).writerows([["seed", "cell", "outcome", "t", "x", "y", "z", "guide_x", "gate"], *rows])
