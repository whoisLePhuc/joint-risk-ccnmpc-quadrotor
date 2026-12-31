"""Trajectories of one random-map seed for the example figure: the first F1 seed in which UNI/share times out and both UNI/sum and OPT/sum arrive."""
import csv

from analyse import RES, load
from configs import cell
from runner import get, run_episode

d = load("f1_factorial.csv")
CELLS = ("UNI_share", "UNI_sum", "OPT_sum")
WANT = dict(zip(CELLS, ("timeout", "safe", "safe")))
seed = next(s for s in sorted(d["random_UNI_share"]) if all(d[f"random_{c}"][s]["outcome"] == o for c, o in WANT.items()))
rows = []
for c in CELLS:
    log = []
    r = run_episode(cell("random", *c.split("_")), seed, on_step=lambda k, t, x, o, ctrl, L: log.append(
        [round(t, 2), *(round(float(v), 4) for v in x[:3]), int(get(L, ctrl, "gate_action"))]))
    ref = d[f"random_{c}"][seed]
    assert r["outcome"] == ref["outcome"] and abs(r["path_m"] - float(ref["path_m"])) < 1e-3, (c, r, ref)
    rows += [[seed, c, r["outcome"], *q] for q in log]
    print(seed, c, r["outcome"], r["t_end_s"], "emergency steps", sum(q[-1] == 3 for q in log))
with open(RES / "example_flight.csv", "w", newline="") as f:
    csv.writer(f).writerows([["seed", "cell", "outcome", "t", "x", "y", "z", "gate"], *rows])
