"""Closed-loop Monte Carlo engine for the paper: C controller DLL + MuJoCo Crazyflie 2.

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
from dataclasses import dataclass, field, replace

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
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
MODES = {"OPT": 0, "UNI": 1, "DIRECT": 2, "DIRECT_N": 3, "IRA": 4}
DP = ctypes.POINTER(ctypes.c_double)


def ptr(a: np.ndarray):
    return a.ctypes.data_as(DP)


@dataclass(frozen=True)
class Config:
    name: str
    mode: str = "OPT"
    options: tuple[tuple[str, float], ...] = ()  # passed to ccmpc_set_option
    smc: bool = True
    solver: str = "spg"         # "ipopt": every NLP is solved by ipopt_loop.py (not real time)
    scenario: str = "narrow"
    n_obs: int = 20
    duration_s: float = 45.0
    wind_std: float = 0.35      # m/s^2, white, held 50 ms
    wind_bias: float = 0.0      # m/s^2, constant horizontal wind of random direction
    torque_std: float = 0.0     # N*m, white, held 50 ms
    obs_noise_std: float = 0.05
    init_pos_std: float = 0.08
    init_yaw_deg: float = 5.0

    def opt(self, name: str, **kw) -> "Config":
        d = dict(self.options)
        d.update(kw)
        return replace(self, name=name, options=tuple(sorted(d.items())))


_LIB: ctypes.CDLL | None = None
_PLANTS: dict[tuple[str, int, int], MuJoCoPlant] = {}


def lib() -> ctypes.CDLL:
    global _LIB
    if _LIB is None:
        _LIB = load_c_controller(DLL)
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
        n_obs = N_OBS
    lib().ccmpc_set_scenario({"standard": 0, "narrow": 1, "random": 2}[scenario])
    lib().ccmpc_set_obstacle_count(int(n_obs))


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
    return _PLANTS[key]


def run_episode(c: Config, seed: int, on_step=None) -> dict:
    L, plant = lib(), get_plant(c.scenario, c.n_obs, seed)
    n = int(round(c.duration_s / DT)) + 1
    rng = np.random.default_rng(seed)
    dpos = rng.normal(0.0, 1.0, 3) * c.init_pos_std
    dyaw = float(rng.normal()) * c.init_yaw_deg
    wind = rng.normal(0.0, 1.0, (n, 3)) * c.wind_std
    tau = rng.normal(0.0, 1.0, (n, 3)) * c.torque_std
    noise = rng.normal(0.0, 1.0, (n, N_OBS, 3)) * c.obs_noise_std
    head = rng.uniform(0.0, 2.0 * math.pi)
    wind = wind + c.wind_bias * np.array([math.cos(head), math.sin(head), 0.0])

    plant.reset({
        "x": dpos[0], "y": -0.8 + dpos[1], "z": max(0.35, 1.25 + dpos[2]),
        "yaw": math.pi / 2 + math.radians(dyaw),
    })
    goal = np.zeros(7)
    L.ccmpc_get_goal(ptr(goal))
    x = np.ascontiguousarray(plant.get_state_13().reshape(-1), dtype=np.float64)
    ctrl = L.ccmpc_create()
    out, clr = CcmpcStepOutput(), ctypes.c_double()
    prev_ref, hold = None, 0
    err, solve, risk, fov, near = [], [], [], [], np.inf
    outcome, t_end, path = "timeout", c.duration_s, 0.0
    try:
        z0 = np.ascontiguousarray(_obs_pos(0.0) + noise[0])
        L.ccmpc_reset(ctrl, ptr(x), ptr(z0))
        L.ccmpc_set_risk_mode(ctrl, MODES[c.mode])
        L.ccmpc_set_smc_enabled(ctrl, int(c.smc))
        for k_, v in (("sensor_seed", 7.0 + 7919.0 * seed), *c.options):
            if not L.ccmpc_set_option(ctrl, k_.encode(), float(v)):
                raise ValueError(f"option {k_}={v} rejected")
        if c.solver == "ipopt":
            from ipopt_loop import attach
            keep = attach(L, ctrl, c.mode)  # noqa: F841  the callback must outlive the flight
        for k in range(n):
            t = k * DT
            z = np.ascontiguousarray(_obs_pos(t) + noise[k])
            L.ccmpc_step(ctrl, ptr(x), ptr(z), ctypes.byref(out))
            solve.append(out.solve_time_ms)
            risk.append(out.sum_actual_risk)
            fov.append(out.fov_max_viol_m)
            if prev_ref is not None:
                err.append(float(np.linalg.norm(x[:3] - prev_ref)))
            prev_ref = np.array(out.x_ref_next[:3])
            if on_step is not None:
                on_step(k, t, x, out, ctrl, L)
            plant.set_external_wrench(MASS * wind[k], tau[k])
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
    eps = dict(c.options).get("total_eps", 0.10)
    r, s = np.asarray(risk), np.asarray(solve)
    return {
        "config": c.name, "mode": c.mode, "seed": seed, "scenario": c.scenario, "n_obs": c.n_obs,
        "eps": eps, "smc": int(c.smc), "outcome": outcome, "t_end_s": round(t_end, 3),
        "y_end_m": round(float(x[1]), 3), "min_clearance_m": round(float(near), 4),
        "path_m": round(path, 3), "mean_sum_risk": float(r.mean()), "max_sum_risk": float(r.max()),
        "frac_over_eps": float((r > eps).mean()), "max_fov_viol_m": round(float(np.max(fov)), 4),
        "track_rmse_m": float(np.sqrt(np.mean(np.square(err)))) if err else float("nan"),
        "solve_mean_ms": round(float(s.mean()), 3), "solve_p99_ms": round(float(np.percentile(s, 99)), 3),
        "solve_max_ms": round(float(s.max()), 3),
    }


def _job(a):
    return run_episode(*a)


def run(configs: list[Config], seeds, csv_path, workers: int = 22, chunksize: int = 2) -> list[dict]:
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
