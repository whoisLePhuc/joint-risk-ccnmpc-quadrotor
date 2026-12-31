"""Obstacle prediction of the controller, harmonic against constant velocity, for the prediction figure.

The two filters are a Python copy of fov_depth_kf.c and horizon_cov.c. `check` compares the copy with the controller library step by step.
Writes ../results/prediction_example.csv and ../results/prediction_error.csv.  python prediction.py"""
import csv

import numpy as np
from analyse import RES
from configs import FIXED, blocks
from runner import DT, N_OBS, _obs_pos, get_plant, lib, run_episode

H = 20
QA, QC, QW = 0.15, 0.01, 0.05


def harmonic(x, dt=DT):
    """One step of the model and its Jacobian; x[..., 4] = position, velocity, centre, squared frequency."""
    p, v, c = x[..., 0], x[..., 1], x[..., 2]
    w2 = np.clip(x[..., 3], 0, 16)
    F = np.zeros(x.shape + (4,))
    F[..., 2, 2] = F[..., 3, 3] = 1
    d, w = p - c, np.sqrt(np.maximum(w2, 1e-6))
    cw, sw = np.cos(w * dt), np.sin(w * dt)
    small = w2 < 1e-6
    x1 = np.stack([np.where(small, p + v * dt - 0.5 * w2 * d * dt**2, c + d * cw + v * sw / w), np.where(small, v - w2 * d * dt, -d * w * sw + v * cw), c, w2], -1)
    rows = [[cw, sw / w, 1 - cw, (-d * dt * sw + v * (dt * cw / w - sw / w**2)) / (2 * w)], [-w * sw, cw, w * sw, (-d * (sw + w * dt * cw) - v * dt * sw) / (2 * w)]]
    flat = [[1 - 0.5 * w2 * dt**2, dt, 0.5 * w2 * dt**2, -0.5 * d * dt**2], [-w2 * dt, 1, w2 * dt, -d * dt]]
    for r in range(2):
        for k in range(4):
            F[..., r, k] = np.where(small, flat[r][k], rows[r][k])
    return x1, F


def q4():
    Q = np.zeros((4, 4))
    Q[:2, :2] = QA**2 * np.array([[DT**4 / 4, DT**3 / 2], [DT**3 / 2, DT**2]])
    Q[2, 2], Q[3, 3] = QC**2 * DT, QW**2 * DT
    return Q


def update(xp, Pp, z, r):
    K = Pp[..., 0] / (Pp[..., 0, 0] + r)[..., None]
    x = xp + K * (z - xp[..., 0])[..., None]
    A = np.eye(xp.shape[-1]) - K[..., None] * np.eye(xp.shape[-1])[0]
    P = A @ Pp @ np.swapaxes(A, -1, -2) + r * K[..., None] * K[..., None, :]
    return x, 0.5 * (P + np.swapaxes(P, -1, -2)) + 1e-12 * np.eye(xp.shape[-1])


class Filters:
    """Both filters for all obstacles and axes: arrays [obstacle, axis, state]."""

    def __init__(self, z0, dyn, r0):
        self.dyn, self.r = dyn, r0
        self.cv, self.Pcv = np.stack([z0, 0 * z0], -1), np.broadcast_to(np.diag([0.02**2, 0.065**2]), z0.shape + (2, 2)).copy()
        self.h, self.Ph = np.stack([z0, 0 * z0, z0, 0 * z0 + 2], -1), np.broadcast_to(np.diag([0.05**2 + 0.02**2, 1, 0.36, 16]), z0.shape + (4, 4)).copy()
        self.F = np.array([[1, DT], [0, 1]])
        s2 = np.where(dyn, 0.60, 0.05)[:, None, None, None] ** 2
        self.Qcv = s2 * np.array([[DT**4 / 4, DT**3 / 2], [DT**3 / 2, DT**2]])

    def step(self, z):
        xp, Pp = self.cv @ self.F.T, self.F @ self.Pcv @ self.F.T + self.Qcv
        fixed = ~self.dyn
        inst = np.clip(((z - xp[..., 0]) ** 2 - Pp[..., 0, 0])[fixed].mean(), 0.003**2, 0.15**2)
        self.r = 0.8 * self.r + 0.2 * inst
        self.cv, self.Pcv = update(xp, Pp, z, self.r)
        hp, F = harmonic(self.h)
        self.h, self.Ph = update(hp, F @ self.Ph @ np.swapaxes(F, -1, -2) + q4(), z, self.r)
        for x in (self.cv, self.h):
            x[..., 1] = np.clip(x[..., 1], -3.5, 3.5)
        self.h[..., 3] = np.clip(self.h[..., 3], 0, 16)

    def predict(self):
        """Mean and standard deviation of the harmonic prediction, mean of the constant-velocity one; [step 0..H, obstacle, axis]."""
        x, P, m, s = self.h, self.Ph, [self.h[..., 0]], [np.sqrt(self.Ph[..., 0, 0])]
        for _ in range(H):
            x, F = harmonic(x)
            P = F @ P @ np.swapaxes(F, -1, -2) + q4()
            m.append(x[..., 0]); s.append(np.sqrt(P[..., 0, 0]))
        k = np.arange(H + 1)[:, None, None] * DT
        return np.array(m), np.array(s), self.cv[..., 0] + k * self.cv[..., 1]


def scene(motion):
    lib().ccmpc_set_obs_motion_profile({"sine": 0, "stopgo": 1}[motion])
    get_plant("narrow", 20)
    import ctypes
    pres, dyn = (ctypes.c_int * N_OBS)(), (ctypes.c_int * N_OBS)()
    lib().ccmpc_get_obs_present(pres, dyn)
    return np.array(dyn[:]) != 0


def check(seed=4000, steps=300):
    """Largest difference between this copy and the library over the first steps of a flight (position m, velocity m/s)."""
    for name, attr in (("full", "h"), ("no_ekf", "cv")):
        worst, st = [0.0, 0.0], {}
        cfg = blocks("fixed", {**FIXED, "duration_s": steps * DT}, (name,))[0]
        dyn = scene("sine")
        rng = np.random.default_rng(seed)
        rng.normal(size=3); rng.normal(); rng.normal(size=(steps + 1, 3))
        noise = rng.normal(0.0, 1.0, (steps + 1, N_OBS, 3)) * cfg.obs_noise_std

        def cmp(k, t, x, out, ctrl, L):
            z = _obs_pos(t) + noise[k]
            if k == 0:
                st["f"] = Filters(z, dyn, R0)
                return
            st["f"].step(z)
            X = getattr(st["f"], attr)
            for s in range(10):
                i = out.slot_track_id[s] - 1
                if out.slot_active[s] and dyn[i]:
                    e = np.abs(np.array(out.slot_obs_hat[s][:]) - np.r_[X[i, :, 0], X[i, :, 1]])
                    worst[0], worst[1] = max(worst[0], e[:3].max()), max(worst[1], e[3:].max())

        run_episode(cfg, seed, on_step=cmp)
        print(f"check {name}: position {worst[0]:.2e} m, velocity {worst[1]:.2e} m/s")
        assert max(worst) < 1e-6


R0 = 0.003**2

if __name__ == "__main__":
    check()
    T, WARM, NOISE = 60.0, 5.0, 20
    n, rows, ex = int(T / DT), [], []
    for motion in ("sine", "stopgo"):
        dyn = scene(motion)
        truth = np.array([_obs_pos(k * DT) for k in range(n + H + 1)])
        axis = np.ptp(truth, axis=0) > 0.05      # the axes along which an obstacle moves
        E = {"harmonic": [], "constant velocity": []}
        for s in range(NOISE):
            z = truth + np.random.default_rng([s, 5]).normal(0, 0.05, truth.shape)
            f = Filters(z[0], dyn, R0)
            for k in range(1, n):
                f.step(z[k])
                if k * DT >= WARM:
                    m, sd, c = f.predict()
                    t = truth[k:k + H + 1]
                    E["harmonic"].append(((m - t) ** 2)[:, axis].mean(1)); E["constant velocity"].append(((c - t) ** 2)[:, axis].mean(1))
                    if s == 0 and k * DT <= 20:
                        i, a = np.argwhere(axis)[0]
                        ex += [[motion, k, h, round(k * DT, 2), z[k, i, a].round(4), *(round(float(q[h, i, a]), 4) for q in (truth[k:k + H + 1], m, sd, c))] for h in range(H + 1)]
        for name, e in E.items():
            r = np.sqrt(np.mean(e, 0))
            rows += [[motion, name, round(h * DT, 2), round(float(r[h]), 5)] for h in range(H + 1)]
            print(motion, name, "rms error at 0.5 s %.3f m, at 1 s %.3f m" % (r[10], r[20]))
        print(motion, "moving axes", int(axis.sum()))
    for name, head, data in (("prediction_error.csv", ["motion", "model", "ahead_s", "rmse_m"], rows), ("prediction_example.csv", ["motion", "step", "ahead", "t", "measured", "truth", "harmonic", "harmonic_std", "cv"], ex)):
        with open(RES / name, "w", newline="", encoding="utf-8") as fh:
            csv.writer(fh).writerows([head, *data])
