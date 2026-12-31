"""Fly the proposed controller of the paper once and print the result.

python fly.py [--map fixed|random] [--seed N] [--variant full|baseline|no_commit|...]   (variants: BLOCKS in configs.py)"""
import argparse

from configs import BLOCKS, FIXED, blocks, rnd
from runner import run_episode

if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--map", choices=("fixed", "random"), default="random")
    a.add_argument("--seed", type=int, default=8008)
    a.add_argument("--variant", choices=("baseline", *BLOCKS), default="full")
    q = a.parse_args()
    cell = "release" if q.variant == "baseline" else q.variant      # name of the baseline in the result files
    r = run_episode(blocks(q.map, FIXED if q.map == "fixed" else rnd(14), (cell,))[0], q.seed)
    said = {"safe": "arrived", "timeout": "not arrived", "collision": "collision"}[r["outcome"]]
    print(f"{q.variant}, {q.map} map, seed {q.seed}: {said} after {r['t_end_s']:.1f} s, smallest clearance {r['min_clearance_m']:.2f} m, "
          f"mean solver and filter time {r['solve_mean_ms']:.1f} ms")
