"""Exploration on random maps, seeds 4000-4079, switch and keep 4100-4219 (never reuse them for a confirmatory run). Usage: python pilot.py homotopy|lane_memory|side_hold|switch|keep [workers]"""
import pathlib
import sys

from runner import Config, run

BASE = dict(mode="UNI", filter="sum", scenario="random", n_obs=14, duration_s=60.0)
PILOTS = {
    "homotopy": [Config(f"{m}_{f}_h{int(h)}", **{**BASE, "mode": m, "filter": f}, homotopy=h) for m, f in (("UNI", "sum"), ("UNI", "off")) for h in (False, True)],
    "lane_memory": [Config(f"lane{w:g}", **BASE, lane_scale=w) for w in (0.01, 1.0, 4.0, 16.0, 64.0)],
    "side_hold": [Config(f"hold{w:g}", **BASE, guide_hold_s=w) for w in (0.0, 1.0, 2.0, 4.0, 8.0)],
    "switch": [Config(f"hold{h:g}_sw{int(b)}", **BASE, guide_hold_s=h, guide_switch=b) for h, b in ((4.0, False), (4.0, True), (8.0, False), (8.0, True), (15.0, False), (15.0, True))],
    "keep": [Config(f"keep{c:g}", **BASE, guide_keep=c) for c in (0.001, 0.01, 0.05, 0.2, 0.5, 0.8)],      # cost discount instead of a timed hold
}

if __name__ == "__main__":
    name = sys.argv[1]
    rows = run(PILOTS[name], range(4100, 4220) if name in ("switch", "keep") else range(4000, 4080), pathlib.Path(__file__).resolve().parents[1] / "results/pilot" / f"{name}.csv", workers=int(sys.argv[2]) if len(sys.argv) > 2 else 16)
    for c in PILOTS[name]:
        q = [r["outcome"] for r in rows if r["config"] == c.name]
        print(c.name, {o: q.count(o) for o in ("safe", "collision", "timeout")})
