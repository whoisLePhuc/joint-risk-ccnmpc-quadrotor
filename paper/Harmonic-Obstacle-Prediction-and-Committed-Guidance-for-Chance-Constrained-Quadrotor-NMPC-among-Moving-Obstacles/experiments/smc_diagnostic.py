"""Why the sliding-mode term matters: tracking of the plan with and without it, 20 pilot seeds per scene (descriptive).  python smc_diagnostic.py"""
import concurrent.futures as cf

import numpy as np
from configs import FIXED, blocks, rnd
from runner import run_episode

COLS = ("step error v_y (m/s)", "rms step error v (m/s)", "rms step error rate (rad/s)", "speed (m/s)", "rms rate (rad/s)", "planned v_y at next step", "pitch command change")


def one(a):
    cfg, seed = a
    q, last = [], {}

    def step(k, t, x, out, ctrl, L):
        ref = np.array(out.x_ref_next[:])
        if last:
            e = x - last["ref"]
            q.append([e[4], np.linalg.norm(e[3:6]), np.linalg.norm(e[10:13]), np.linalg.norm(x[3:6]), np.linalg.norm(x[10:13]), ref[4], out.u_cmd[2] - last["u"]])
        last.update(ref=ref, u=out.u_cmd[2])

    r = run_episode(cfg, seed, on_step=step)
    q = np.array(q)
    return cfg.name, r["outcome"], r["t_end_s"], [q[:, 0].mean(), np.sqrt((q[:, 1] ** 2).mean()), np.sqrt((q[:, 2] ** 2).mean()), q[:, 3].mean(), np.sqrt((q[:, 4] ** 2).mean()), q[:, 5].mean(), q[:, 6].std()]


if __name__ == "__main__":
    jobs = [(c, s) for s in range(4000, 4020) for sc, k in (("fixed", FIXED), ("random", rnd(14))) for c in blocks(sc, k, ("full", "no_smc"))]
    with cf.ProcessPoolExecutor(8) as ex:
        R = list(ex.map(one, jobs))
    for n in dict.fromkeys(r[0] for r in R):
        A = np.array([r[3] for r in R if r[0] == n])
        print(n, "time %.1f" % np.mean([r[2] for r in R if r[0] == n]), " | ".join(f"{c} {v:.3g}" for c, v in zip(COLS, A.mean(0))))
