"""E4: SPG (all risk modes) vs IPOPT on identical NLP instances recorded in closed loop.

IPOPT solves the same soft-constrained problem jointly in (U, delta), multiple shooting, with the
hinges written exactly through slack variables. Its controls are rolled out exactly
and scored by the same objective, which agrees with the C code (column cost_check_rel).
"""
import concurrent.futures as cf
import csv
import ctypes
import sys
import time

import casadi as ca
import numpy as np
from runner import MODES, ROOT, Config, lib, run_episode

N, K = 20, 10
G, M, DL = 9.81, 0.027, 0.30
IX, IY, IZ, DA, DZ = 2.3951e-5, 2.3951e-5, 3.2347e-5, 4e-5, 1e-5
UB = np.array([0.085, 0.002, 0.002, 0.0004])
FIELDS = [("x_hat", 13), ("pg", 3), ("eps", ()), ("d_min", ()), ("d_max", ()), ("n_act", ()),
          ("q_tgt", (21, 4)), ("fov_n", (20, 5, 3)), ("slot_active", 10), ("slot_is_dyn", 10),
          ("slot_s_mat", (10, 9)), ("slot_pred", (10, 21, 3)), ("slot_sigma_w", (21, 10)),
          ("U0", (20, 4)), ("U", (20, 4)), ("delta", (20, 10)), ("cost0", ()), ("cost", ()),
          ("iters", ()), ("solve_ms", ())]
DT = np.dtype([(n, "f8", s) for n, s in FIELDS])


def f_ode(x, u):
    q = x[6:10] / ca.norm_2(x[6:10])
    w, a, b, c = q[0], q[1], q[2], q[3]
    wx, wy, wz = x[10], x[11], x[12]
    az = G + u[0] / M
    return ca.vertcat(
        x[3], x[4], x[5],
        2 * (a * c + w * b) * az - DL * x[3], 2 * (b * c - w * a) * az - DL * x[4],
        (1 - 2 * (a * a + b * b)) * az - G - DL * x[5],
        0.5 * (-a * wx - b * wy - c * wz), 0.5 * (w * wx + b * wz - c * wy),
        0.5 * (w * wy + c * wx - a * wz), 0.5 * (w * wz + a * wy - b * wx),
        (u[1] - (IZ - IY) * wy * wz - DA * wx) / IX, (u[2] - (IX - IZ) * wz * wx - DA * wy) / IY,
        (u[3] - (IY - IX) * wx * wy - DZ * wz) / IZ)


def rk4():
    x, u, h = ca.SX.sym("x", 13), ca.SX.sym("u", 4), 0.05
    k1 = f_ode(x, u); k2 = f_ode(x + h / 2 * k1, u); k3 = f_ode(x + h / 2 * k2, u); k4 = f_ode(x + h * k3, u)
    n = x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return ca.Function("F", [x, u], [ca.vertcat(n[:6], n[6:10] / ca.norm_2(n[6:10]), n[10:])])


def objective(I, X, U, D, hinge, sq):
    """Stage costs of cost_only(); hinge(g,w1,eta,w2) and sq(g)=max(g,0)^2 are supplied by the caller."""
    J = 0
    wp, wv, wr = ca.DM([2.2, 2.2, 3.0]), ca.DM([1.5, 1.5, 1.8]), ca.DM([2.0, 2.0, 0.5])
    b = np.array([-1.62, 1.62, -1.5, 23.5, 0.0, 2.55])
    for k in range(N + 1):
        x, sc = X[:, k], 6.0 if k == N else 1.0
        qd = ca.dot(x[6:10], ca.DM(I["q_tgt"][k]))
        J += sc * (ca.dot(wp, (x[:3] - ca.DM(I["pg"])) ** 2) + ca.dot(wv, x[3:6] ** 2)
                   + ca.dot(wr, x[10:13] ** 2) + 80.0 * (1 - qd ** 2))
        J += 3e5 * (sq(b[0] + 0.30 - x[0]) + sq(x[0] - b[1] + 0.30) + sq(b[4] + 0.28 - x[2]) + sq(x[2] - b[5] + 0.28))
        if k == 0:
            continue
        J += hinge(ca.sqrt(ca.sumsqr(x[3:6]) + 1e-8) - 1.95, 4000.0, 0.15, 2e4)
        J += 10.0 * sq(-0.20 - x[4])
        J += 2000.0 * sq(0.68 - (x[6] ** 2 - x[7] ** 2 - x[8] ** 2 + x[9] ** 2))
        for s in range(K):
            if not I["slot_active"][s]:
                continue
            y = ca.DM(I["slot_s_mat"][s].reshape(3, 3)) @ (x[:3] - ca.DM(I["slot_pred"][s, k]))
            dw = ca.sqrt(ca.sumsqr(y) + 1e-6)
            sig = I["slot_sigma_w"][k, s]
            if sig > 1e-12:
                p = 0.5 * (1 - ca.erf((dw - 1) / sig / np.sqrt(2)))
                J += 2 * D[k - 1, s] ** 2 + hinge(p - D[k - 1, s], 42000.0, 0.003, 4.5e5)
            on = 1.14 + (0.06 if I["slot_is_dyn"][s] else 0.0)
            J += (1 + 1.5 * np.exp(-0.35 * (k - 1))) * 9000.0 * sq(on - dw)
        for f in range(5):
            vf = ca.dot(ca.DM(I["fov_n"][k - 1, f]), x[:3] - X[:3, k - 1]) - (0.06 if f < 4 else 3.0)
            J += hinge(vf + 0.016, 122000.0, 0.017, 1.25e6)
    rc, rd = ca.DM([0.05, 10, 10, 5]), ca.DM([0.05, 120, 120, 20])
    for k in range(N):
        J += ca.dot(rc, U[:, k] ** 2)
        if k < N - 1:
            J += ca.dot(rd, (U[:, k + 1] - U[:, k]) ** 2)
    return J


def np_hinge(g, w1, eta, w2):
    g = ca.fmax(g, 0)
    return ca.if_else(g < eta, (0.5 * w1 / eta + w2) * g * g, w1 * (g - 0.5 * eta) + w2 * g * g)


def rollout(F, x0, U):
    X = [np.asarray(x0, float)]
    for k in range(N):
        X.append(np.array(F(X[-1], U[k])).ravel())
    return np.array(X)


def cost_check(I, F):
    X = rollout(F, I["x_hat"], I["U"])
    return float(objective(I, ca.DM(X.T), ca.DM(I["U"].T), ca.DM(I["delta"]), np_hinge, lambda g: ca.fmax(g, 0) ** 2))


def ipopt(I, F, U_init, max_time=20.0):
    X, U, D = ca.MX.sym("X", 13, N + 1), ca.MX.sym("U", 4, N), ca.MX.sym("D", N, K)
    S, g_sl, s_val = [], [], []

    def sq(g):
        s = ca.MX.sym("s"); S.append(s); g_sl.append(g - s); s_val.append(ca.fmax(g, 0)); return s * s

    def hinge(g, w1, eta, w2):
        a, b = ca.MX.sym("a"), ca.MX.sym("b")
        S.extend([a, b]); g_sl.append(g - a - b)
        gp = ca.fmax(g, 0)
        s_val.extend([ca.fmax(gp - eta, 0), ca.fmin(gp, eta)])
        return w1 * a + 0.5 * w1 / eta * b * b + w2 * (a + b) ** 2

    us = ca.DM(UB)
    J = objective(I, X, ca.repmat(us, 1, N) * U, D, hinge, sq)  # U scaled to [-1, 1]
    dyn = ca.horzcat(*[X[:, k + 1] - F(X[:, k], us * U[:, k]) for k in range(N)])
    act = np.zeros((N, K), bool)
    for s in range(K):
        act[:, s] = bool(I["slot_active"][s]) & (I["slot_sigma_w"][1:, s] > 1e-12)
    w = ca.vertcat(ca.vec(X), ca.vec(U), ca.vec(D), *S)
    g = ca.vertcat(ca.vec(X[:, 0] - ca.DM(I["x_hat"])), ca.vec(dyn), ca.sum1(ca.vec(D)), *g_sl)
    ng_eq = 13 * (N + 1)
    lbg = np.r_[np.zeros(ng_eq), -np.inf, -np.inf * np.ones(len(g_sl))]
    ubg = np.r_[np.zeros(ng_eq), I["eps"], np.zeros(len(g_sl))]
    ns = len(S)
    lbx = np.r_[-np.inf * np.ones(13 * (N + 1)), -np.ones(4 * N), np.where(act, I["d_min"], 0).ravel("F"), np.zeros(ns)]
    ubx = np.r_[np.inf * np.ones(13 * (N + 1)), np.ones(4 * N), np.where(act, I["d_max"], 0).ravel("F"), np.inf * np.ones(ns)]
    X0 = rollout(F, I["x_hat"], U_init)
    D0 = np.where(act, I["eps"] / max(1, act.sum()), 0.0)
    s0 = np.array(ca.Function("s", [X, U, D], [ca.vertcat(*s_val)])(X0.T, (U_init / UB).T, D0)).ravel()
    sol = ca.nlpsol("s", "ipopt", {"x": w, "f": J, "g": g}, {
        "print_time": False, "ipopt.print_level": 0, "ipopt.sb": "yes", "ipopt.max_cpu_time": max_time,
        "ipopt.tol": 1e-6, "ipopt.mu_init": 1e-2, "ipopt.max_iter": 1000})
    t0 = time.perf_counter()
    r = sol(x0=np.r_[X0.ravel(), (U_init / UB).ravel(), D0.ravel("F"), s0], lbx=lbx, ubx=ubx, lbg=lbg, ubg=ubg)
    ms = 1e3 * (time.perf_counter() - t0)
    st = sol.stats()
    wv = np.array(r["x"]).ravel()
    Uo = np.clip(wv[13 * (N + 1):13 * (N + 1) + 4 * N].reshape(N, 4), -1, 1) * UB
    # Score the exact rollout of the controls, not IPOPT's own value (its dynamics hold only to tolerance).
    o = 13 * (N + 1) + 4 * N
    J = I.copy()
    J["U"][...] = Uo
    J["delta"][...] = np.where(act, np.clip(wv[o:o + N * K].reshape(N, K, order="F"), I["d_min"], I["d_max"]), 0)
    return cost_check(J, F), float(r["f"]), ms, st["return_status"], st["iter_count"]


def record(seed, every=37):
    buf = []

    def on_step(k, t, x, out, ctrl, L):
        if k % every == every - 1:
            a = np.zeros((), DT)
            assert L.ccmpc_get_instance(ctrl, a.ctypes.data) == 1
            buf.append(a)

    run_episode(Config("rec", options=(("record_instance", 1),)), seed, on_step=on_step)
    return buf


def job(seed):
    F = rk4()
    L = lib()
    ctrl = L.ccmpc_create()
    rows = []
    for idx, I0 in enumerate(record(seed)):
        def spg(mode, budget, U0=None, outer=4, minit=0, full=0):
            I = I0.copy()
            if U0 is not None:
                I["U0"][...] = U0
            L.ccmpc_set_option(ctrl, b"iter_budget", float(budget))
            L.ccmpc_set_option(ctrl, b"ira_outer", float(outer))
            L.ccmpc_set_option(ctrl, b"min_iters", float(minit))
            L.ccmpc_set_option(ctrl, b"full_linesearch", float(full))
            assert L.ccmpc_solve_instance(ctrl, I.ctypes.data, MODES[mode]) == 1
            return I
        a = spg("OPT", 64)
        row = {"seed": seed, "idx": idx, "n_act": float(a["n_act"]), "sum_delta": float(a["delta"].sum()),
               "cost_check_rel": abs(cost_check(a, F) - float(a["cost"])) / float(a["cost"])}
        for name, r in (("opt64", a), ("optv64", spg("OPT", 64, full=1)),
                        ("opt1000", spg("OPT", 1000, minit=1000)), ("optv1000", spg("OPT", 1000, minit=1000, full=1)),
                        ("directn1000", spg("DIRECT_N", 1000, minit=1000)), ("uni64", spg("UNI", 64)),
                        ("ira64", spg("IRA", 64)), ("ira1000", spg("IRA", 1000, outer=10, minit=1000)),
                        ("direct64", spg("DIRECT", 64)), ("directn64", spg("DIRECT_N", 64))):
            row |= {f"J_{name}": float(r["cost"]), f"ms_{name}": float(r["solve_ms"]), f"it_{name}": float(r["iters"])}
        try:
            f, f_own, ms, status, it = ipopt(I0, F, I0["U0"])
            row |= {"J_ipopt": f, "J_ipopt_own": f_own, "ms_ipopt": ms, "it_ipopt": it, "status": status}
        except RuntimeError as e:
            row |= {"J_ipopt": float("nan"), "J_ipopt_own": float("nan"), "ms_ipopt": float("nan"), "it_ipopt": -1, "status": str(e)[:60]}
        rows.append(row)
    L.ccmpc_destroy(ctrl)
    return rows


if __name__ == "__main__":
    seeds = range(1300, 1300 + (int(sys.argv[1]) if len(sys.argv) > 1 else 20))
    with cf.ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 20) as ex:
        rows = [r for rs in ex.map(job, seeds) for r in rs]
    out = ROOT / "paper/results/e4_solver.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(len(rows), "instances ->", out)
