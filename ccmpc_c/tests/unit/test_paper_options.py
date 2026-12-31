"""Options added for the paper: SUM mode, filter tests, budget, random maps. Run: pytest ccmpc_c/tests/unit"""
import ctypes
import pathlib
import shutil
import subprocess
import sys
from dataclasses import replace

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "paper" / "Harmonic-Obstacle-Prediction-and-Committed-Guidance-for-Chance-Constrained-Quadrotor-NMPC-among-Moving-Obstacles" / "experiments"))
from runner import Config, get, lib, random_map, run_episode  # noqa: E402

BASE = Config("t", duration_s=12.0)
KEYS = ("outcome", "path_m", "min_clearance_m", "gate0", "gate3", "plan_ok_sum", "max_sum_risk")


def _same(a, b):
    return all(a[k] == b[k] for k in KEYS)


def test_native_filter_test_is_the_released_pairing():
    for mode, native, other in (("OPT", "sum", "share"), ("UNI", "share", "sum")):
        c = replace(BASE, mode=mode)
        ref = run_episode(c, 21)
        assert _same(ref, run_episode(replace(c, filter=native), 21))
        assert not _same(ref, run_episode(replace(c, filter=other), 21))


@pytest.mark.parametrize("mode", ["OPT", "UNI", "SUM"])
@pytest.mark.parametrize("eps", [0.02, 0.10])
def test_plan_flags_match_the_definitions(mode, eps):
    """Share test implies sum test; the flags agree with sum(p) and max(p) of the same plan."""
    rec = []
    run_episode(replace(BASE, mode=mode, eps=eps), 22, on_step=lambda k, t, x, o, c, L: rec.append(
        [get(L, c, q) for q in ("plan_sum_p", "plan_max_p", "plan_n_act", "plan_ok_sum", "plan_ok_share", "total_eps")]))
    s, m, n, ok_sum, ok_share, e = np.array(rec).T
    assert (e == eps).all() and n.max() == 200
    assert (ok_sum >= ok_share).all()
    assert (s[ok_sum == 1] <= eps + 1e-5).all() and (m[ok_sum == 1] <= 0.005 + 2e-6).all()
    assert (m[ok_share == 1] <= eps / n[ok_share == 1] + 2e-6).all()
    assert ok_sum.sum() > ok_share.sum()


def test_sum_mode_needs_no_allocation_but_holds_the_budget():
    r = run_episode(replace(BASE, mode="SUM", filter="off", duration_s=20.0), 23)
    assert r["plan_over_eps"] < 0.05 * r["ticks"] and r["plan_in_B"] > 0
    assert r["path_m"] != run_episode(replace(BASE, mode="OPT", filter="off", duration_s=20.0), 23)["path_m"]


def test_options_survive_reset_and_reject_garbage():
    L = lib()
    c = L.ccmpc_create()
    try:
        assert L.ccmpc_set_option(c, b"filter_test", 1.0) == 1 and L.ccmpc_set_option(c, b"rho_scale", 0.1) == 1
        L.ccmpc_reset(c, None, None)
        assert get(L, c, "filter_test") == 1 and get(L, c, "rho_scale") == 0.1
        for name, val in ((b"nope", 1.0), (b"total_eps", 0.0), (b"total_eps", 0.7), (b"filter_test", 3.0), (b"rho_scale", 0.0),
                          (b"total_eps", float("nan"))):
            assert L.ccmpc_set_option(c, name, val) == 0
        assert L.ccmpc_get_option(c, b"nope", ctypes.byref(ctypes.c_double())) == 0
    finally:
        L.ccmpc_destroy(c)


def test_side_hold_is_off_by_default_and_acts_when_on():
    c = Config("h", mode="UNI", filter="sum", scenario="random", n_obs=14, duration_s=20.0)
    ref = run_episode(c, 4011)                      # a seed that gets stuck early
    assert _same(ref, run_episode(replace(c, guide_hold_s=0.0, lane_scale=1.0), 4011))
    hold = run_episode(replace(c, guide_hold_s=2.0), 4011)
    assert not _same(ref, hold)
    assert not _same(hold, run_episode(replace(c, guide_hold_s=2.0, guide_switch=True), 4011))
    assert _same(ref, run_episode(replace(c, guide_switch=True), 4011))      # acts only together with a hold


def test_design_switches_act_and_are_off_by_default():
    c = Config("d", mode="UNI", filter="sum", scenario="random", n_obs=14, duration_s=20.0)
    ref = run_episode(c, 4011)
    for k in (dict(guide_keep=0.5), dict(guide_off=True), dict(pred="cv"), dict(smc=False), dict(motion="stopgo")):
        assert not _same(ref, run_episode(replace(c, **k), 4011)), k
    assert _same(ref, run_episode(c, 4011))      # nothing leaks into the next flight


def test_keep_rule_with_weight_one_only_compares_costs():
    c = Config("d", mode="UNI", filter="sum", scenario="random", n_obs=14, duration_s=20.0)
    assert not _same(run_episode(replace(c, guide_keep=1.0), 4011), run_episode(replace(c, guide_keep=0.1), 4011))


def test_wind_moves_the_vehicle_and_flights_repeat():
    a, b = (run_episode(replace(BASE, duration_s=3.0), 24)["path_m"] for _ in range(2))
    assert a == b != run_episode(replace(BASE, duration_s=3.0, wind_std=0.0), 24)["path_m"]


def test_random_map_is_used_and_reproducible():
    a, b = random_map(5, 14), random_map(6, 14)
    assert (a[:, 6] > -50).sum() == 14 and not np.allclose(a, b)
    c = Config("r", scenario="random", n_obs=14, duration_s=4.0)
    r = [run_episode(c, s)["path_m"] for s in (5, 5, 6)]
    assert r[0] == r[1] != r[2]


def _cc():
    cc = shutil.which("gcc") or shutil.which("clang")
    if cc:
        return [cc]
    pytest.importorskip("ziglang")
    return [sys.executable, "-m", "ziglang", "cc"] + (["-target", "x86_64-windows-gnu"] if sys.platform == "win32" else [])


def test_adjoint_gradient(tmp_path):
    exe = tmp_path / "check_gradient.exe"
    src = [f"src/{s}.c" for s in ("quad_dynamics", "env_corridor", "voxel_ocbe", "fov_depth_kf", "horizon_cov", "smc_tracker", "ccmpc_api")]
    subprocess.run([*_cc(), "-O2", "-std=c99", "-Iinclude", "-o", str(exe), "tests/unit/check_gradient.c", *src, "-lm"],
                   cwd=ROOT / "ccmpc_c", check=True, capture_output=True)
    r = subprocess.run([str(exe)], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout
