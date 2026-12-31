"""IPOPT as the solver inside the closed loop: same start point, same objective, same frozen quantities as SPG.

The NLP is built once per process with the instance as parameters: multiple shooting, hinges written with slack variables.
OPT optimises (U, delta) jointly; UNI fixes delta_i = eps / n. If the exact rollout of the result is not
better than the start point, the built-in solver is used for that period (counted in STATS).
"""
import ctypes

import casadi as ca
import numpy as np
from e4_solver import DT, K, N, UB, rk4

CB = ctypes.CFUNCTYPE(ctypes.c_int, ctypes.c_void_p)
STATS = {"calls": 0, "fallback": 0, "not_solved": 0, "ms": 0.0}
NX = 13 * (N + 1)
_S = None


def _objective(P, X, U, D, hinge, sq):
    """objective() of e4_solver.py with the instance P as symbols; act multiplies the obstacle terms."""
    J = 0
    wp, wv, wr = ca.DM([2.2, 2.2, 3.0]), ca.DM([1.5, 1.5, 1.8]), ca.DM([2.0, 2.0, 0.5])
    b = np.array([-1.62, 1.62, -1.5, 23.5, 0.0, 2.55])
    for k in range(N + 1):
        x, sc = X[:, k], 6.0 if k == N else 1.0
        qd = ca.dot(x[6:10], P["q"][:, k])
        J += sc * (ca.dot(wp, (x[:3] - P["pg"]) ** 2) + ca.dot(wv, x[3:6] ** 2) + ca.dot(wr, x[10:13] ** 2) + 80.0 * (1 - qd ** 2))
        if k == 0:
            continue
        J += 3e5 * (sq(b[0] + 0.30 - x[0]) + sq(x[0] - b[1] + 0.30) + sq(b[4] + 0.28 - x[2]) + sq(x[2] - b[5] + 0.28))
        J += hinge(ca.sqrt(ca.sumsqr(x[3:6]) + 1e-8) - 1.95, 4000.0, 0.15, 2e4)
        J += 10.0 * sq(-0.20 - x[4])
        J += 2000.0 * sq(0.68 - (x[6] ** 2 - x[7] ** 2 - x[8] ** 2 + x[9] ** 2))
        for s in range(K):
            on = P["act"][s]
            y = ca.reshape(P["S"][:, s], 3, 3).T @ (x[:3] - P["o"][3 * s:3 * s + 3, k])
            dw = ca.sqrt(ca.sumsqr(y) + 1e-6)
            p = 0.5 * (1 - ca.erf((dw - 1) / P["sig"][k, s] / np.sqrt(2)))
            J += 2 * D[k - 1, s] ** 2 + hinge(on * (p - D[k - 1, s]) - (1 - on), 42000.0, 0.003, 4.5e5)
            J += (1 + 1.5 * np.exp(-0.35 * (k - 1))) * 9000.0 * sq(on * (1.14 + 0.06 * P["dyn"][s] - dw) - (1 - on))
        for f in range(5):
            vf = ca.dot(P["f"][5 * (k - 1) + f, :].T, x[:3] - X[:3, k - 1]) - (0.06 if f < 4 else 3.0)
            J += hinge(vf + 0.016, 122000.0, 0.017, 1.25e6)
    rc, rd = ca.DM([0.05, 10, 10, 5]), ca.DM([0.05, 120, 120, 20])
    for k in range(N):
        J += ca.dot(rc, U[:, k] ** 2)
        if k < N - 1:
            J += ca.dot(rd, (U[:, k + 1] - U[:, k]) ** 2)
    return J


class Solver:
    def __init__(self, tol=1e-4, max_iter=200):
        SX = ca.SX
        P = {"x0": SX.sym("x0", 13), "pg": SX.sym("pg", 3), "q": SX.sym("q", 4, N + 1), "f": SX.sym("f", 5 * N, 3), "act": SX.sym("act", K),
             "dyn": SX.sym("dyn", K), "S": SX.sym("S", 9, K), "o": SX.sym("o", 3 * K, N + 1), "sig": SX.sym("sig", N + 1, K)}
        self.keys = list(P)
        pv = ca.vertcat(*[ca.vec(v) for v in P.values()])
        F = rk4()
        X, U, D = SX.sym("X", 13, N + 1), SX.sym("U", 4, N), SX.sym("D", N, K)
        sl, gs, sv = [], [], []

        def sq(g):
            s = SX.sym("s"); sl.append(s); gs.append(g - s); sv.append(ca.fmax(g, 0)); return s * s

        def hinge(g, w1, eta, w2):
            a, b = SX.sym("a"), SX.sym("b")
            sl.extend([a, b]); gs.append(g - a - b); gp = ca.fmax(g, 0)
            sv.extend([ca.fmax(gp - eta, 0), ca.fmin(gp, eta)])
            return w1 * a + 0.5 * w1 / eta * b * b + w2 * (a + b) ** 2

        us = ca.DM(UB)
        J = _objective(P, X, ca.repmat(us, 1, N) * U, D, hinge, sq)
        dyn = ca.horzcat(*[X[:, k + 1] - F(X[:, k], us * U[:, k]) for k in range(N)])
        g = ca.vertcat(ca.vec(X[:, 0] - P["x0"]), ca.vec(dyn), ca.sum1(ca.vec(D)), *gs)
        self.ns, self.ng = len(sl), len(gs)
        self.nlp = ca.nlpsol("s", "ipopt", {"x": ca.vertcat(ca.vec(X), ca.vec(U), ca.vec(D), *sl), "f": J, "g": g, "p": pv}, {
            "print_time": False, "ipopt.print_level": 0, "ipopt.sb": "yes", "ipopt.tol": tol, "ipopt.mu_init": 1e-2, "ipopt.max_iter": max_iter, "error_on_fail": False})
        # exact rollout from (U, D): states, slack start values and cost
        Xr = [P["x0"]]
        for k in range(N):
            Xr.append(F(Xr[-1], us * U[:, k]))
        Xr = ca.horzcat(*Xr)
        sl2 = ca.Function("sl", [X, U, D, pv], [ca.vertcat(*sv)])(Xr, U, D, pv)
        Jr = ca.Function("jr", [ca.vertcat(ca.vec(X), ca.vec(U), ca.vec(D), *sl), pv], [J])(ca.vertcat(ca.vec(Xr), ca.vec(U), ca.vec(D), sl2), pv)
        self.roll = ca.Function("roll", [U, D, pv], [Xr, sl2, Jr])

    def params(self, I):
        a = I["slot_active"] > 0.5
        sg = I["slot_sigma_w"]
        v = {"x0": I["x_hat"], "pg": I["pg"], "q": I["q_tgt"].T, "f": I["fov_n"].reshape(5 * N, 3), "act": a.astype(float), "dyn": I["slot_is_dyn"],
             "S": np.where(a[:, None], I["slot_s_mat"], 0).T, "o": np.where(a[:, None, None], I["slot_pred"], 0).transpose(0, 2, 1).reshape(3 * K, N + 1),
             "sig": np.where((sg > 1e-12) & a[None, :], sg, 1.0)}
        return np.concatenate([np.asarray(v[k], float).ravel("F") for k in self.keys])

    def solve(self, I, uniform):
        """Returns U, delta, cost of the exact rollout, cost of the start point, IPOPT status."""
        pv, a = self.params(I), I["slot_active"] > 0.5
        act = np.broadcast_to(a[None, :], (N, K)) & (I["slot_sigma_w"][1:] > 1e-12)
        n, dmin, dmax = max(1, act.sum()), float(I["d_min"]), float(I["d_max"])
        D0 = np.where(act, np.clip(float(I["eps"]) / n, dmin, dmax), 0.0)
        lo, hi = (D0, D0) if uniform else (np.where(act, dmin, 0.0), np.where(act, dmax, 0.0))
        U0 = (I["U0"] / UB).T
        X0, s0, J0 = self.roll(U0, D0, pv)
        lbx = np.r_[np.full(NX, -np.inf), -np.ones(4 * N), lo.ravel("F"), np.zeros(self.ns)]
        ubx = np.r_[np.full(NX, np.inf), np.ones(4 * N), hi.ravel("F"), np.full(self.ns, np.inf)]
        lbg = np.r_[np.zeros(NX), -np.inf, np.full(self.ng, -np.inf)]
        ubg = np.r_[np.zeros(NX), max(float(I["eps"]), D0.sum()), np.zeros(self.ng)]
        r = self.nlp(x0=np.r_[np.array(X0).ravel("F"), U0.ravel("F"), D0.ravel("F"), np.array(s0).ravel()], p=pv, lbx=lbx, ubx=ubx, lbg=lbg, ubg=ubg)
        w = np.array(r["x"]).ravel()
        U = np.clip(w[NX:NX + 4 * N].reshape(4, N, order="F"), -1, 1)
        D = np.clip(w[NX + 4 * N:NX + 4 * N + N * K].reshape(N, K, order="F"), lo, hi)
        J = float(self.roll(U, D, pv)[2])
        return U.T * UB, D, J, float(J0), self.nlp.stats()


def solver():
    global _S
    if _S is None:
        _S = Solver()
    return _S


def attach(L, ctrl, mode):
    assert mode in ("OPT", "UNI")
    L.ccmpc_set_option(ctrl, b"record_instance", 1.0)
    s = solver()

    @CB
    def cb(ptr):
        try:
            I = np.ctypeslib.as_array(ctypes.cast(ptr, ctypes.POINTER(ctypes.c_double)), (DT.itemsize // 8,)).view(DT)[0]
            U, D, J, J0, st = s.solve(I, mode == "UNI")
            STATS["calls"] += 1
            STATS["not_solved"] += not st["success"]
            if not (np.isfinite(J) and J < J0):
                STATS["fallback"] += 1
                return 0
            I["U"][...] = U
            I["delta"][...] = D
            return 1
        except Exception as e:  # an exception must not cross the C boundary
            print("ipopt_loop:", repr(e), flush=True)
            STATS["calls"] += 1; STATS["fallback"] += 1
            return 0

    L.ccmpc_set_external_solver(ctrl, cb)
    return cb
