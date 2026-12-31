"""Closed-loop Monte Carlo engine for the paper: v1.0.2 controller DLL + MuJoCo Crazyflie 2.

Every configuration sees the same disturbance realisation for a given seed (initial pose, wind,
torque, obstacle measurement noise, vehicle sensor noise), so outcomes are paired by seed.
An episode ends at the first of: collision (any contact, or 6 cm sphere clearance < 0),
goal reached (within 0.35 m for 1 s), or timeout. The three outcomes are mutually exclusive.
"""
from __future__ import annotations

import concurrent.futures as cf
import csv
import ctypes
import json
import math
import os
import pathlib
import sys
import time
from dataclasses import dataclass

import numpy as np

ROOT = next(p for p in pathlib.Path(__file__).resolve().parents if (p / "ccmpc_c").is_dir())
for p in (ROOT, ROOT / "ccmpc_c" / "scripts"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from perception_fov.corridor import CorridorOptions  # noqa: E402
from simulation.infrastructure.mujoco.plant import MuJoCoPlant  # noqa: E402
from view_c_mujoco_3d import CcmpcStepOutput, load_c_controller  # noqa: E402

DLL = pathlib.Path(os.environ.get("CCMPC_DLL", ROOT / "ccmpc_c" / "build" / "ccmpc_controller.dll"))
MASS = 0.027
DT = 0.05
N_OBS = 20
MODES = {"OPT": 0, "UNI": 1, "SUM": 3}
FILTERS = {"native": 0, "sum": 1, "share": 2, "off": 0}
DP = ctypes.POINTER(ctypes.c_double)


def ptr(a: np.ndarray):
    return a.ctypes.data_as(DP)


@dataclass(frozen=True)
class Config:
    """Defaults = released configuration v1.0.2 (AL, no distance hinge, no homotopy, harmonic EKF, filter 0.15 s)."""
    name: str
    mode: str = "OPT"           # how the optimiser treats risk: OPT, UNI, SUM
    filter: str = "native"      # acceptance test of the safety filter: native, sum, share, off
    eps: float = 0.10
    rho_scale: float = 1.0      # scale of the augmented-Lagrangian penalty
    guide_switch: bool = False  # take another side when a hold ended without progress
    guide_hold_s: float = 0.0   # keep the chosen side for this long when the guidance sees no free line (0 = release)
    guide_keep: float = 0.0     # discount on the cost of the passage chosen before (0 = off)
    guide_off: bool = False     # no guidance planner, the target is the goal
    pred: str = "harmonic"      # obstacle prediction: harmonic, cv
    smc: bool = True            # sliding-mode correction
    motion: str = "sine"        # true motion of the obstacles: sine, stopgo (outside the model of the EKF)
    lane_scale: float = 1.0     # scale of the lane memory in the guidance planner
    homotopy: bool = False      # left/right/over seeds of the optimiser (off in the release)
    delta_max: float = 0.005    # cap of one pair (OPT, SUM, and the sum test)
    scenario: str = "narrow"
    n_obs: int = 20
    duration_s: float = 55.0
    wind_std: float = 0.35      # m/s^2, white, held 50 ms
    obs_noise_std: float = 0.05
    init_pos_std: float = 0.08
    init_yaw_deg: float = 5.0


_LIB: ctypes.CDLL | None = None
_PLANTS: dict[tuple[str, int, int], MuJoCoPlant] = {}


def lib() -> ctypes.CDLL:
    global _LIB
    if _LIB is None:
        _LIB = load_c_controller(DLL)
        vp, i, d = ctypes.c_void_p, ctypes.c_int, ctypes.c_double
        for name, args in {"ccmpc_set_option": [vp, ctypes.c_char_p, d], "ccmpc_get_option": [vp, ctypes.c_char_p, DP],
                           "ccmpc_set_custom_map": [DP], "ccmpc_get_obs_present": [ctypes.POINTER(i)] * 2,
                           "ccmpc_get_corridor": [DP], "ccmpc_set_delta_max": [vp, d],
                           "ccmpc_set_ablation": [vp, i, i, i, i, i, d], "ccmpc_set_al_feas": [vp, i, i],
                           "ccmpc_set_psf_horizon": [vp, i], "ccmpc_set_pred_model": [vp, i], "ccmpc_set_smc_enabled": [vp, i], "ccmpc_set_obs_motion_profile": [i]}.items():
            getattr(_LIB, name).argtypes = args
    return _LIB


def _obs_pos(t: float) -> np.ndarray:
    b = np.zeros((N_OBS, 3))
    lib().ccmpc_get_obs_pos(float(t), ptr(b))
    return b


def random_map(seed: int, n_obs: int) -> np.ndarray:
    """n_obs obstacles, one per slice of the narrow corridor (y = 2.2 .. 20.2 m), so each can be passed alone.

    40 % fixed pillars, 30 % pillars that oscillate sideways, 30 % boxes that oscillate vertically.
    Columns: size xyz, yaw, is_dynamic, center xyz, amplitude xyz, frequency (Hz), phase."""
    r = np.random.default_rng([seed, 77])
    m = np.zeros((N_OBS, 13))
    m[:, :3], m[:, 5:8] = 0.4, np.c_[np.zeros(N_OBS), -100.0 - 10.0 * np.arange(N_OBS), np.full(N_OBS, 1.25)]
    for i in range(n_obs):
        y = 2.2 + 18.0 / n_obs * (i + 0.5 + r.uniform(-0.3, 0.3))
        kind, ph = r.choice(3, p=[0.4, 0.3, 0.3]), r.uniform(0, 2 * math.pi)
        if kind == 0:
            w = r.uniform(0.40, 0.60)
            m[i] = [w, w, 2.4, r.uniform(-math.pi / 4, math.pi / 4), 0, r.uniform(-1.1, 1.1), y, 1.25, 0, 0, 0, 0, 0]
        elif kind == 1:
            m[i] = [0.44, 0.44, 2.1, 0, 1, r.uniform(-0.3, 0.3), y, 1.20, r.uniform(0.3, 0.6), 0, 0, r.uniform(0.20, 0.32), ph]
        else:
            m[i] = [0.60, 0.42, 0.44, 0, 1, r.uniform(-0.9, 0.9), y, 1.25, 0, 0, r.uniform(0.40, 0.45), r.uniform(0.30, 0.40), ph]
    return m


def set_scene(scenario: str, n_obs: int, seed: int = 0) -> None:
    if scenario == "random":
        lib().ccmpc_set_custom_map(ptr(np.ascontiguousarray(random_map(seed, n_obs))))
    lib().ccmpc_set_scenario({"standard": 0, "narrow": 1, "random": 2}[scenario])


def get_plant(scenario: str, n_obs: int, seed: int = 0) -> MuJoCoPlant:
    """MuJoCo scene built from the C environment, so both sides share one geometry."""
    set_scene(scenario, n_obs, seed)
    key = (scenario, n_obs, seed if scenario == "random" else 0)
    if key not in _PLANTS:
        if scenario == "random":      # one map per seed: keep only the current one
            for k in [k for k in _PLANTS if k[0] == "random"]:
                del _PLANTS[k]
        size, yaw = np.zeros((N_OBS, 3)), np.zeros(N_OBS)
        lib().ccmpc_get_obs_specs(ptr(size), ptr(yaw))
        present, dyn = (ctypes.c_int * N_OBS)(), (ctypes.c_int * N_OBS)()
        lib().ccmpc_get_obs_present(present, dyn)
        b, goal = np.zeros(6), np.zeros(7)
        lib().ccmpc_get_corridor(ptr(b))
        lib().ccmpc_get_goal(ptr(goal))
        obstacles = [
            {
                "type": "dynamic" if dyn[i] else "static",
                "physical_shape": "box",
                "box_size_lwh": size[i].tolist(),
                "yaw_deg": math.degrees(yaw[i]),
                "position_fn": (lambda t, i=i: _obs_pos(t)[i]),
            }
            for i in range(N_OBS)
            if present[i]
        ]
        _PLANTS[key] = MuJoCoPlant(
            x0_vals={"x": 0.0, "y": -0.8, "z": 1.25, "yaw": math.pi / 2},
            goal_pos=dict(zip("xyz", goal[:3])),
            obstacles=obstacles,
            corridor_options=CorridorOptions(enabled=True, **dict(zip(
                ("x_min", "x_max", "y_min", "y_max", "z_min", "z_max"), map(float, b)))),
        )
        # one C call per substep instead of one per obstacle; same positions
        row = [i for i in range(N_OBS) if present[i]]
        ids = [(mid, row[i]) for i, mid in _PLANTS[key].dynamic_mocap_ids.items()]
        mids, rows = np.array([q[0] for q in ids], int), np.array([q[1] for q in ids], int)
        buf = np.zeros((N_OBS, 3))
        pb, get_pos, mocap = ptr(buf), lib().ccmpc_get_obs_pos, _PLANTS[key].data

        def update(time_s: float) -> None:
            get_pos(float(time_s), pb)
            mocap.mocap_pos[mids] = buf[rows]

        _PLANTS[key]._update_dynamic_obstacles = update
    return _PLANTS[key]


def configure(L, ctrl, c: Config, seed: int) -> None:
    """Released settings plus the factors of the study. Call after ccmpc_reset."""
    L.ccmpc_set_risk_mode(ctrl, MODES[c.mode])
    L.ccmpc_set_delta_max(ctrl, c.delta_max)
    L.ccmpc_set_ablation(ctrl, 1, int(c.homotopy), 1, 1, 0, -1.0)     # guidance, homotopy, FOV, probability term, no distance hinge
    L.ccmpc_set_al_feas(ctrl, 1, int(c.filter != "off"))
    L.ccmpc_set_psf_horizon(ctrl, 3)
    L.ccmpc_set_pred_model(ctrl, {"cv": 0, "harmonic": 2}[c.pred])
    L.ccmpc_set_smc_enabled(ctrl, int(c.smc))
    for k, v in (("total_eps", c.eps), ("filter_test", FILTERS[c.filter]), ("rho_scale", c.rho_scale), ("lane_scale", c.lane_scale), ("guide_hold_s", c.guide_hold_s), ("guide_switch", c.guide_switch), ("guide_keep", c.guide_keep), ("guide_off", c.guide_off),
                 ("sensor_seed", 7.0 + 7919.0 * seed)):
        if not L.ccmpc_set_option(ctrl, k.encode(), float(v)):
            raise ValueError(f"option {k}={v} rejected")


def get(L, ctrl, name: str) -> float:
    v = ctypes.c_double()
    assert L.ccmpc_get_option(ctrl, name.encode(), ctypes.byref(v)) == 1
    return v.value


def run_episode(c: Config, seed: int, on_step=None) -> dict:
    lib().ccmpc_set_obs_motion_profile({"sine": 0, "stopgo": 1}[c.motion])      # global in the library: set for every flight
    L, plant = lib(), get_plant(c.scenario, c.n_obs, seed)
    n = int(round(c.duration_s / DT)) + 1
    rng = np.random.default_rng(seed)
    dpos = rng.normal(0.0, 1.0, 3) * c.init_pos_std
    dyaw = float(rng.normal()) * c.init_yaw_deg
    wind = rng.normal(0.0, 1.0, (n, 3)) * c.wind_std
    noise = rng.normal(0.0, 1.0, (n, N_OBS, 3)) * c.obs_noise_std

    plant.reset({
        "x": dpos[0], "y": -0.8 + dpos[1], "z": max(0.35, 1.25 + dpos[2]),
        "yaw": math.pi / 2 + math.radians(dyaw),
    })
    goal = np.zeros(7)
    L.ccmpc_get_goal(ptr(goal))
    x = np.ascontiguousarray(plant.get_state_13().reshape(-1), dtype=np.float64)
    ctrl = L.ccmpc_create()
    out, clr = CcmpcStepOutput(), ctypes.c_double()
    hold, near, path = 0, np.inf, 0.0
    solve, risk, plan, gate, lane = [], [], [], np.zeros(4, int), []
    outcome, t_end = "timeout", c.duration_s
    try:
        z0 = np.ascontiguousarray(_obs_pos(0.0) + noise[0])
        L.ccmpc_reset(ctrl, ptr(x), ptr(z0))
        configure(L, ctrl, c, seed)
        for k in range(n):
            t = k * DT
            z = np.ascontiguousarray(_obs_pos(t) + noise[k])
            L.ccmpc_step(ctrl, ptr(x), ptr(z), ctypes.byref(out))
            solve.append(out.solve_time_ms)
            lane.append(get(L, ctrl, "lane_x"))
            risk.append(out.sum_actual_risk)
            plan.append([get(L, ctrl, q) for q in ("plan_sum_p", "plan_max_p", "plan_n_act", "plan_ok_sum", "plan_ok_share")])
            if c.filter != "off":
                gate[int(get(L, ctrl, "gate_action"))] += 1
            if on_step is not None:
                on_step(k, t, x, out, ctrl, L)
            # the plant adds this wrench to thrust and torque at every substep
            plant.data.xfrc_applied[plant.quad_id, :3] = MASS * wind[k]
            plant.data.xfrc_applied[plant.quad_id, 3:] = 0.0
            plant.apply_control_and_step(np.array(out.u_cmd[:]), n_substeps=25, time_s=t)
            x_new = np.ascontiguousarray(plant.get_state_13().reshape(-1), dtype=np.float64)
            path += float(np.linalg.norm(x_new[:3] - x[:3]))
            x = x_new
            L.ccmpc_get_clearance(ptr(x), t + DT, None, ctypes.byref(clr))
            near = min(near, clr.value)
            if clr.value < 0.0 or any(plant._last_step_contacts):
                outcome, t_end = "collision", t + DT
                break
            hold = hold + 1 if np.linalg.norm(x[:3] - goal[:3]) < 0.35 else 0
            if hold >= 20:
                outcome, t_end = "safe", t + DT
                break
    finally:
        L.ccmpc_destroy(ctrl)
    P, s, T = np.array(plan), np.asarray(solve), len(solve)
    in_b = (P[:, 0] <= c.eps) & (P[:, 1] > c.eps / np.maximum(P[:, 2], 1))
    return {
        "config": c.name, "mode": c.mode, "filter": c.filter, "seed": seed, "scenario": c.scenario, "n_obs": c.n_obs,
        "eps": c.eps, "rho_scale": c.rho_scale, "outcome": outcome, "t_end_s": round(t_end, 3),
        "y_end_m": round(float(x[1]), 3), "min_clearance_m": round(float(near), 4), "path_m": round(path, 3), "ticks": T,
        # filter: 0 command accepted, 1 blended to the plan, 2 blended to a backup, 3 emergency
        **{f"gate{i}": int(g) for i, g in enumerate(gate)},
        # returned plans, before SMC and filter, judged by both tests and by membership of B
        "plan_ok_sum": int(P[:, 3].sum()), "plan_ok_share": int(P[:, 4].sum()), "plan_in_B": int(in_b.sum()),
        "lane_jumps": int((np.abs(np.diff(lane)) > 0.4).sum()),      # guidance changes its lane by more than 0.4 m in one step
        "plan_over_eps": int((P[:, 0] > c.eps).sum()), "mean_n_act": round(float(P[:, 2].mean()), 1),
        "mean_sum_risk": float(np.mean(risk)), "max_sum_risk": float(np.max(risk)),
        "solve_mean_ms": round(float(s.mean()), 3), "solve_p99_ms": round(float(np.percentile(s, 99)), 3),
    }


def _job(a):
    return run_episode(*a)


def run(configs: list[Config], seeds, csv_path, workers: int = 20, chunksize: int = 2) -> list[dict]:
    """Run every (config, seed) pair, write one CSV sorted by config then seed.

    Finished rows are kept in <csv>.part, so an interrupted run continues where it stopped."""
    csv_path = pathlib.Path(csv_path)
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    seeds = list(seeds)
    jobs = [(c, s) for s in seeds for c in configs]
    order = {c.name: i for i, c in enumerate(configs)}
    assert len(order) == len(configs), "config names must be unique"
    t0 = time.time()
    with cf.ProcessPoolExecutor(workers) as ex:
        part, rows = csv_path.with_suffix(".csv.part"), []
        if part.exists():
            rows = [json.loads(q) for q in part.read_text(encoding="utf-8").splitlines() if q.endswith("}")]
            done = {(r["config"], r["seed"]) for r in rows}
            jobs = [j for j in jobs if (j[0].name, j[1]) not in done]
            print(f"resuming: {len(done)} episodes already done", flush=True)
        log = part.open("a", encoding="utf-8")
        for i, r in enumerate(ex.map(_job, jobs, chunksize=chunksize), 1):
            rows.append(r)
            log.write(json.dumps(r) + "\n"); log.flush()
            if i % max(1, len(jobs) // 10) == 0:
                print(f"{i}/{len(jobs)} episodes, {time.time() - t0:.0f} s", flush=True)
    log.close()
    rows.sort(key=lambda r: (order[r["config"]], r["seed"]))
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    part.unlink()
    print(f"saved {csv_path} ({len(rows)} rows, {time.time() - t0:.0f} s)", flush=True)
    return rows
