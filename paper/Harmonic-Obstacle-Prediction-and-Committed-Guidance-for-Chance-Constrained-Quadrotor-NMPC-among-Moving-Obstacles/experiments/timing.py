"""T1: computing time of one complete controller step (estimation, guidance, NMPC, SMC, filter). One process; run it with nothing else.
Writes results/t1_timing.csv, one row per flight."""
import csv
import pathlib
import time
from dataclasses import replace

import numpy as np
from configs import FIXED, blocks, rnd
from runner import lib, run_episode

OUT = pathlib.Path(__file__).resolve().parents[1] / "results" / "t1_timing.csv"

if __name__ == "__main__":
    L, step, wall = lib(), lib().ccmpc_step, []

    class Timed:
        """The library with a clock around ccmpc_step."""
        def __getattr__(self, n):
            return getattr(L, n)

        @staticmethod
        def ccmpc_step(*a):
            t = time.perf_counter()
            step(*a)
            wall.append(1e3 * (time.perf_counter() - t))

    import runner
    runner._LIB = Timed()
    rows = []
    for tag, scene, dur in (("fixed", FIXED, 55.0), ("random", rnd(14), 60.0)):
        for c in blocks(tag, scene, ("full", "release")):
            for seed in range(8000, 8010):
                wall.clear()
                r = run_episode(replace(c, duration_s=dur), seed)
                w = np.array(wall)
                rows.append({"config": c.name, "seed": seed, "steps": len(w), "outcome": r["outcome"], "mean_ms": round(w.mean(), 3), "p99_ms": round(np.percentile(w, 99), 3),
                             "max_ms": round(w.max(), 3), "over_50ms": int((w > 50).sum()), "sum_ms": round(w.sum(), 1)})
            q = [r for r in rows if r["config"] == c.name]
            n = sum(r["steps"] for r in q)
            print(c.name, f"mean {sum(r['sum_ms'] for r in q) / n:.2f} ms, mean of the 99th percentiles {np.mean([r['p99_ms'] for r in q]):.2f}, max {max(r['max_ms'] for r in q):.1f}, over 50 ms {sum(r['over_50ms'] for r in q)} of {n}", flush=True)
    with OUT.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
