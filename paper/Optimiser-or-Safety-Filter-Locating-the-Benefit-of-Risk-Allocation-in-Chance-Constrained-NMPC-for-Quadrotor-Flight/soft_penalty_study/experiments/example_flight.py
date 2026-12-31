"""One example flight for the paper: trajectories of three modes and a MuJoCo rendering.

The seed is the first one of E1 (eps = 0.10, 20 obstacles) in which the three modes end in the three different
outcomes OPT collision / UNI timeout / IRA safe. It illustrates the outcomes; it is not evidence for a ranking.
"""
import csv
import sys

import mujoco
import numpy as np
import pandas as pd
from runner import DT, ROOT, Config, _obs_pos, get_plant, run_episode

RES = ROOT / "paper/results"
MODES3 = ("OPT", "UNI", "IRA")
T_SHOT, W, H = 17.0, 1500, 1150
VIEW = (4.6, 90.0, -48.0, 0.45)   # camera distance, azimuth, elevation, look-ahead


def pick():
    d = pd.read_csv(RES / "e1_eps_sweep.csv")
    o = d[d.eps == 0.10].pivot(index="seed", columns="mode", values="outcome")
    return int(o.index[(o.OPT == "collision") & (o.UNI == "timeout") & (o.IRA == "safe")][0]), d


def fly(mode, seed, d):
    X = []
    r = run_episode(Config(f"{mode}@0.1", mode=mode, options=(("total_eps", 0.10),)), seed,
                    on_step=lambda k, t, x, out, ctrl, L: X.append([t, *x[:10]]))
    q = d[(d.config == f"{mode}@0.1") & (d.seed == seed)].iloc[0]
    assert (r["outcome"], r["t_end_s"], r["path_m"]) == (q.outcome, q.t_end_s, q.path_m), "does not reproduce E1"
    return np.array(X), r


def shot(X, out, t_shot=T_SHOT, view=VIEW):
    """Frame of the recorded flight at T_SHOT with the flown path behind the vehicle."""
    plant = get_plant("narrow", 20)
    m, dat = plant.model, plant.data
    m.vis.global_.offwidth, m.vis.global_.offheight = W, H
    k = int(round(t_shot / DT))
    # print-friendly colours: light floor, no reflections, static grey and moving violet obstacles
    fl = m.geom("ground").id
    m.geom_matid[fl], m.geom_rgba[fl] = -1, [0.93, 0.93, 0.93, 1]
    for i in range(m.ngeom):
        if m.geom(i).name.startswith("obstacle_geom_"):
            moving = int(m.geom(i).name.rsplit("_", 1)[1]) in plant.dynamic_mocap_ids
            m.geom_rgba[i] = [0.72, 0.65, 0.92, 1] if moving else [0.42, 0.44, 0.48, 1]
    plant.sync_kinematics_at(t_shot)
    dat.qpos[:3], dat.qpos[3:7] = X[k, 1:4], X[k, 7:11]
    mujoco.mj_forward(m, dat)
    cam = mujoco.MjvCamera()
    cam.type = mujoco.mjtCamera.mjCAMERA_FREE
    cam.lookat[:] = X[k, 1:4] + np.array([0.0, view[3], -0.3])
    cam.distance, cam.azimuth, cam.elevation = view[:3]
    with mujoco.Renderer(m, H, W) as r:
        r.update_scene(dat, cam)
        s = r.scene
        s.flags[mujoco.mjtRndFlag.mjRND_REFLECTION] = 0
        for a, b in zip(X[: k: 2, 1:4], X[2: k + 2: 2, 1:4]):
            if s.ngeom >= s.maxgeom:
                break
            g = s.geoms[s.ngeom]
            mujoco.mjv_initGeom(g, mujoco.mjtGeom.mjGEOM_CAPSULE, np.zeros(3), np.zeros(3), np.zeros(9), np.array([0.0, 0.60, 0.48, 1], np.float32))
            mujoco.mjv_connector(g, mujoco.mjtGeom.mjGEOM_CAPSULE, 0.018, a, b)
            s.ngeom += 1
        img = r.render()
    import matplotlib.image as mi
    mi.imsave(out, img)


if __name__ == "__main__":
    seed, d = pick()
    with (RES / "example_flight.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["seed", "mode", "outcome", "t", "x", "y", "z"])
        for m in MODES3:
            X, r = fly(m, seed, d)
            print(m, seed, r["outcome"], r["t_end_s"], len(X))
            w.writerows([seed, m, r["outcome"], round(q[0], 3), *(round(v, 4) for v in q[1:4])] for q in X)
            if m == "IRA":
                shot(X, sys.argv[1] if len(sys.argv) > 1 else ROOT / "paper/tex/fig_scene.png")
