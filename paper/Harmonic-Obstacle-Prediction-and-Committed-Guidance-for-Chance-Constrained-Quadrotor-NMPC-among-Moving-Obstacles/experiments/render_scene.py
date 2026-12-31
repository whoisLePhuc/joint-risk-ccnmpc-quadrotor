"""3D pictures of one simulated flight (proposed controller, random map, seed 8008): a stretch of the corridor with the flown path, and the vehicle from close by.
Writes ../tex/fig_scene.pdf and ../tex/quadrotor.png (used in the block diagram). Colours are set for print; shapes, poses, and path are those of the simulation."""
import pathlib

import mujoco
import numpy as np
from PIL import Image
from configs import blocks, rnd
from style import ACCENT, FIXED, INK, MOVING, plt, rgba
from runner import get_plant, run_episode

OUT = pathlib.Path(__file__).resolve().parents[1] / "tex"
SEED, Y_SHOW = 8008, 9.0
AXES = (rgba(ACCENT),) * 3


def scene(model):
    """White background, light floor, walls as faint panes, no ceiling and no wall towards the camera."""
    for i in range(model.ngeom):
        n = mujoco.mj_id2name(model, mujoco.mjtObj.mjOBJ_GEOM, i) or ""
        if n == "ground":
            model.geom_matid[i], model.geom_rgba[i] = -1, (1, 1, 1, 1)
        elif n in ("corridor_wall_ceiling", "corridor_wall_right", "corridor_wall_front", "corridor_wall_back"):
            model.geom_rgba[i, 3] = 0.0
        elif n.startswith("corridor_wall"):
            model.geom_rgba[i] = (0.86, 0.87, 0.89, 0.55)
        elif n.startswith("obstacle_geom"):
            model.geom_rgba[i] = rgba(MOVING) if model.body_mocapid[model.geom_bodyid[i]] >= 0 else rgba(FIXED)
    model.vis.headlight.ambient[:], model.vis.headlight.diffuse[:], model.vis.headlight.specular[:] = 0.66, 0.42, 0.0
    model.light_diffuse[:] = 0.28      # soft shadows
    model.vis.global_.offwidth, model.vis.global_.offheight = 2400, 1600
    model.vis.quality.shadowsize = 8192
    model.vis.map.znear = 0.0005


def camera(lookat, distance, azimuth, elevation):
    c = mujoco.MjvCamera()
    c.type, c.distance, c.azimuth, c.elevation = mujoco.mjtCamera.mjCAMERA_FREE, distance, azimuth, elevation
    c.lookat[:] = lookat
    return c


def direction(cam):
    a, e = np.radians(cam.azimuth), np.radians(cam.elevation)
    return np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])


def pixel(plant, cam, w, h, p):
    """Image position of a point of the scene."""
    a, e = np.radians(cam.azimuth), np.radians(cam.elevation)
    f = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
    right = np.array([np.sin(a), -np.cos(a), 0.0])
    q = np.asarray(p, float) - (cam.lookat - cam.distance * f)
    s = 0.5 * h / np.tan(np.radians(plant.model.vis.global_.fovy) / 2) / (q @ f)
    return w / 2 + s * (q @ right), h / 2 - s * (q @ np.cross(right, f))


def shot(plant, cam, w, h, path=None, axes=None):
    r = mujoco.Renderer(plant.model, height=h, width=w)
    r.scene.flags[mujoco.mjtRndFlag.mjRND_SKYBOX] = 0
    r.update_scene(plant.data, camera=cam)
    if path is not None:
        for a, b in zip(path[:-1], path[1:]):
            if r.scene.ngeom < r.scene.maxgeom:
                g = r.scene.geoms[r.scene.ngeom]
                mujoco.mjv_initGeom(g, mujoco.mjtGeom.mjGEOM_CAPSULE, np.zeros(3), np.zeros(3), np.zeros(9), np.array(rgba(ACCENT), np.float32))
                mujoco.mjv_connector(g, mujoco.mjtGeom.mjGEOM_CAPSULE, 0.028, a, b)
                r.scene.ngeom += 1
    if axes is not None:
        o, R = axes
        for j, c in enumerate(AXES):
            g = r.scene.geoms[r.scene.ngeom]
            mujoco.mjv_initGeom(g, mujoco.mjtGeom.mjGEOM_ARROW, np.zeros(3), np.zeros(3), np.zeros(9), np.array(c, np.float32))
            mujoco.mjv_connector(g, mujoco.mjtGeom.mjGEOM_ARROW, 0.0022, o, o + 0.075 * R[:, j])
            r.scene.ngeom += 1
    img = r.render().copy()
    r.enable_depth_rendering()
    img[r.render() > 35.0] = 255      # nothing hit: background
    r.close()
    return img


def main():
    cfg = blocks("random", rnd(14), ("full",))[0]
    plant, xs, snap = get_plant("random", 14, SEED), [], {}

    def keep(k, t, x, out, ctrl, L):
        xs.append(x[:3].copy())
        if not snap and x[1] > Y_SHOW:
            snap.update(k=k, qpos=plant.data.qpos.copy(), mocap=plant.data.mocap_pos.copy(), x=x.copy())

    print(run_episode(cfg, SEED, on_step=keep)["outcome"], "shown at", snap_t := snap["k"] * 0.05, "s")
    plant.data.qpos[:], plant.data.mocap_pos[:] = snap["qpos"], snap["mocap"]
    mujoco.mj_forward(plant.model, plant.data)
    scene(plant.model)
    m, x = plant.model, snap["x"]
    m.vis.global_.fovy = 24
    W, H = 2400, 1150
    cam = camera((0.0, 8.1, 1.0), 17.0, 152, -21)
    wide = shot(plant, cam, W, H, np.array(xs[: snap["k"] + 1])[::3])
    at = pixel(plant, cam, W, H, x[:3])
    m.vis.global_.fovy = 1.25      # same camera, longer lens: the inset
    zoom = shot(plant, camera(x[:3], np.linalg.norm(x[:3] - (cam.lookat - cam.distance * direction(cam))), cam.azimuth, cam.elevation), 900, 700)
    m.vis.global_.fovy = 24
    for i in range(m.ngeom):      # the close view shows the vehicle alone
        if (mujoco.mj_id2name(m, mujoco.mjtObj.mjOBJ_GEOM, i) or "x").startswith(("ground", "corridor", "obstacle")):
            m.geom_rgba[i, 3] = 0.0
    q = x[6:10]
    R = np.zeros(9)
    mujoco.mju_quat2Mat(R, q)
    R = R.reshape(3, 3)
    w, h = 1300, 1150
    yaw = np.degrees(np.arctan2(R[1, 0], R[0, 0]))
    near = camera(x[:3] + (0, 0, 0.014), 0.42, yaw + 145, -28)
    close = shot(plant, near, w, h, axes=(x[:3] + 0.004 * R[:, 2], R))

    bare = shot(plant, camera(x[:3] + (0, 0, 0.004), 0.36, yaw + 145, -28), 900, 700)
    ys, xs_ = np.where(bare.min(2) < 250)
    Image.fromarray(bare[ys.min():ys.max() + 1, xs_.min():xs_.max() + 1]).save(OUT / "quadrotor.png")

    top, bottom, left, right = 60, 1090, 200, 1100      # crop the empty borders
    fig, ax = plt.subplots(1, 2, figsize=(7.1, 2.25), gridspec_kw={"width_ratios": [W / (bottom - top), (right - left) / 860]})
    ax[0].imshow(wide, interpolation="lanczos")
    ax[0].set_ylim(bottom, top)
    ax[1].imshow(close, interpolation="lanczos")
    ax[1].set_xlim(left, right)
    ax[1].set_ylim(1010, 150)
    for a in ax:
        a.set_axis_off()
    ax[0].plot(*at, "o", ms=11, mfc="none", mec=INK, mew=1.1)
    box = (1560, 2130, 1070, 690)      # inset: left, right, bottom, top in pixels of the wide picture
    ax[0].imshow(zoom, extent=box, interpolation="lanczos", zorder=3)
    ax[0].plot([box[0], box[1], box[1], box[0], box[0]], [box[2], box[2], box[3], box[3], box[2]], color=INK, lw=0.9, zorder=4)
    ax[0].plot([at[0] + 28, box[0]], [at[1] + 30, box[3]], color=INK, lw=0.7, zorder=4)
    ax[0].set_xlim(0, W)
    ax[0].set_ylim(bottom, top)
    for j, n in enumerate(("$x_b$", "$y_b$", "$z_b$")):
        u, v = pixel(plant, near, w, h, x[:3] + 0.004 * R[:, 2] + 0.049 * R[:, j])
        ax[1].text(u, v, n, fontsize=9, color=INK, ha="center", va="center")
    ax[0].set_title("(a) corridor with fixed (grey) and moving (green) obstacles, flown path (blue)", pad=2)
    ax[1].set_title("(b) vehicle and body frame", pad=2)
    fig.subplots_adjust(0, 0, 1, 0.92, wspace=0.02)
    fig.savefig(OUT / "fig_scene.pdf", dpi=330)


if __name__ == "__main__":
    main()
