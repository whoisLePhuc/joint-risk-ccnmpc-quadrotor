"""Independent MuJoCo rigid-body plant for the legacy 13-state NMPC demo.

MuJoCo is imported lazily so the ODE/CC-MPC command-line simulation does not
require binary or OpenGL dependencies.
"""

from __future__ import annotations

import numpy as np

from simulation.control.ccmpc_13state.core import G, M, obstacle_pos_at as _motion_pos_at, quat_from_euler
from simulation.core.vehicle import DEFAULT_QUADROTOR
from simulation.infrastructure.resources import resource_root


def obstacle_pos_at(obstacle, time_s: float):
    """Obstacle centre at absolute time; ``position_fn`` overrides the motion model."""
    fn = obstacle.get("position_fn")
    return tuple(fn(time_s)) if fn is not None else _motion_pos_at(obstacle, time_s)


def _menagerie_assets(fpv_vfov_deg: float = 58.0) -> dict[str, bytes]:
    """Return the vendored Crazyflie MJCF and OBJ files as a MuJoCo VFS."""
    model_root = resource_root() / "models" / "bitcraze_crazyflie_2"
    paths = [model_root / "cf2.xml", *sorted((model_root / "assets").glob("*.obj"))]
    assets = {path.relative_to(model_root).as_posix(): path.read_bytes() for path in paths}
    cf2_xml = assets["cf2.xml"].decode("utf-8")
    anchor = '<camera name="track" pos="-1 0 .5" xyaxes="0 -1 0 1 0 2" mode="trackcom"/>'
    fpv_tag = (
        f'\n      <camera name="drone_fpv" pos="0.06 0 0.015" '
        f'xyaxes="0 -1 0 0 0 1" fovy="{float(fpv_vfov_deg):.2f}"/>'
    )
    if anchor in cf2_xml and 'name="drone_fpv"' not in cf2_xml:
        assets["cf2.xml"] = cf2_xml.replace(anchor, anchor + fpv_tag, 1).encode("utf-8")
    return assets


class MuJoCoPlant:
    """Crazyflie 2 rigid body driven by total thrust and body torques.

    The airframe, collision meshes, mass and inertia come from Google DeepMind's
    MuJoCo Menagerie model. Scenario objects are added by a separate scene layer.
    """

    def __init__(
        self,
        x0_vals,
        goal_pos,
        obstacles,
        mj_dt: float = 0.002,
        corridor_options=None,
        fpv_vfov_deg: float = 58.0,
        include_ghost_drone: bool = False,
    ):
        try:
            import mujoco
        except ModuleNotFoundError as exc:
            raise RuntimeError(
                "MuJoCo is optional; install with `pip install -r requirements-ui.txt`"
            ) from exc

        self.mujoco = mujoco
        self.corridor_options = corridor_options
        self.obstacles = [dict(item) for item in obstacles]
        obstacle_xml: list[str] = []
        for index, obstacle in enumerate(self.obstacles):
            x, y, z = obstacle_pos_at(obstacle, 0.0)
            yaw_deg = float(obstacle.get("yaw_deg", 0.0))
            if obstacle.get("physical_shape") == "box" and obstacle.get("box_size_lwh") is not None:
                hx, hy, hz = (0.5 * float(v) for v in obstacle["box_size_lwh"])
                gtype, gsize = "box", f"{hx} {hy} {hz}"
            elif obstacle.get("is_ellipsoid", False) and obstacle.get("semi_axes") is not None:
                a, b, c = (float(v) for v in obstacle["semi_axes"])
                gtype, gsize = "ellipsoid", f"{a} {b} {c}"
            else:
                gtype, gsize = "sphere", f"{float(obstacle['radius'])}"
            if obstacle["type"] == "dynamic":
                obstacle_xml.append(
                    f'<body name="obstacle_{index}" mocap="true" pos="{x} {y} {z}">'
                    f'<geom name="obstacle_geom_{index}" type="{gtype}" euler="0 0 {yaw_deg}" size="{gsize}" '
                    'rgba="0.85 0.18 0.12 0.65" contype="1" conaffinity="1"/>'
                    "</body>"
                )
            else:
                # Static obstacles live directly in <worldbody> so mj_multiRay hits rotated boxes reliably.
                obstacle_xml.append(
                    f'<geom name="obstacle_geom_{index}" type="{gtype}" pos="{x} {y} {z}" '
                    f'euler="0 0 {yaw_deg}" size="{gsize}" '
                    'rgba="0.85 0.18 0.12 0.65" contype="1" conaffinity="1"/>'
                )

        wall_xml = ""
        wall_names: list[str] = []
        if corridor_options is not None and getattr(corridor_options, "enabled", False):
            from perception_fov.corridor import build_corridor_walls_xml

            wall_xml, wall_names = build_corridor_walls_xml(corridor_options, visual_only=False)

        ghost_xml = ""
        if include_ghost_drone:
            ghost_xml = """
            <body name="cf2_ghost" mocap="true" pos="0 0 0.1">
              <geom name="cf2_ghost_0" type="mesh" mesh="cf2_0" rgba="1.00 0.58 0.14 0.96" group="2" contype="0" conaffinity="0"/>
              <geom name="cf2_ghost_1" type="mesh" mesh="cf2_1" rgba="0.95 0.28 0.12 0.96" group="2" contype="0" conaffinity="0"/>
              <geom name="cf2_ghost_2" type="mesh" mesh="cf2_2" rgba="1.00 0.80 0.25 0.96" group="2" contype="0" conaffinity="0"/>
              <geom name="cf2_ghost_3" type="mesh" mesh="cf2_3" rgba="1.00 0.40 0.16 0.96" group="2" contype="0" conaffinity="0"/>
              <geom name="cf2_ghost_4" type="mesh" mesh="cf2_4" rgba="1.00 0.65 0.35 0.96" group="2" contype="0" conaffinity="0"/>
              <geom name="cf2_ghost_5" type="mesh" mesh="cf2_5" rgba="0.88 0.20 0.08 0.96" group="2" contype="0" conaffinity="0"/>
              <geom name="cf2_ghost_6" type="mesh" mesh="cf2_6" rgba="1.00 0.85 0.65 0.96" group="2" contype="0" conaffinity="0"/>
            </body>"""

        goal_x, goal_y, goal_z = (float(goal_pos[axis]) for axis in ("x", "y", "z"))
        xml = f"""
        <mujoco model="crazyflie_2_nmpc_plant">
          <include file="cf2.xml"/>
          <asset>
            <texture name="workbench_sky" type="skybox" builtin="gradient"
                     rgb1="0.10 0.14 0.22" rgb2="0.02 0.03 0.06" width="512" height="3072"/>
            <texture name="workbench_floor_grid" type="2d" builtin="checker"
                     rgb1="0.16 0.19 0.24" rgb2="0.23 0.27 0.34"
                     width="512" height="512"/>
            <material name="workbench_floor_grid" texture="workbench_floor_grid" texrepeat="20 20"
                      reflectance="0.12"/>
          </asset>
          <visual>
            <global offwidth="960" offheight="720"/>
            <headlight ambient="0.45 0.45 0.45" diffuse="0.75 0.75 0.75"
                       specular="0.20 0.20 0.20"/>
            <map znear="0.01"/>
            <rgba haze="0.15 0.20 0.30 1"/>
          </visual>
          <worldbody>
            <light pos="3 -4 8" dir="-0.2 0.3 -1" directional="true"/>
            <geom name="ground" type="plane" size="40 40 0.1" material="workbench_floor_grid"/>
            <camera name="fixed_view" pos="8 -10 7" xyaxes="0.78 0.62 0 -0.30 0.38 0.87"/>
            <site name="goal_marker" type="sphere" pos="{goal_x} {goal_y} {goal_z}"
                  size="0.12" rgba="1.0 0.78 0.05 0.95"/>
            {ghost_xml}
            {wall_xml}
            {"".join(obstacle_xml)}
          </worldbody>
        </mujoco>
        """
        self.model = mujoco.MjModel.from_xml_string(
            xml, assets=_menagerie_assets(fpv_vfov_deg=fpv_vfov_deg)
        )
        self.data = mujoco.MjData(self.model)
        self.model.opt.timestep = float(mj_dt)
        self.model.opt.gravity[:] = [0.0, 0.0, -G]
        self.quad_id = mujoco.mj_name2id(self.model, mujoco.mjtObj.mjOBJ_BODY, "cf2")
        self.fpv_camera_id = int(
            mujoco.mj_name2id(self.model, mujoco.mjtObj.mjOBJ_CAMERA, "drone_fpv")
        )
        self.quad_geom_ids = {
            geom_id
            for geom_id in range(self.model.ngeom)
            if int(self.model.geom_bodyid[geom_id]) == self.quad_id
            and int(self.model.geom_contype[geom_id]) != 0
        }
        self.obstacle_geom_to_index = {
            int(mujoco.mj_name2id(self.model, mujoco.mjtObj.mjOBJ_GEOM, f"obstacle_geom_{index}")): index
            for index in range(len(self.obstacles))
        }
        self.obstacle_geom_ids = set(self.obstacle_geom_to_index.keys())
        self.wall_geom_ids = {
            int(mujoco.mj_name2id(self.model, mujoco.mjtObj.mjOBJ_GEOM, name))
            for name in wall_names
        }
        self.ground_geom_id = mujoco.mj_name2id(self.model, mujoco.mjtObj.mjOBJ_GEOM, "ground")
        # Ground and corridor walls are hazard surfaces too: flying into the floor
        # or corridor boundaries is a genuine safety failure and must be included
        # in the primary collision metric.
        self.hazard_geom_ids = self.obstacle_geom_ids | self.wall_geom_ids | {self.ground_geom_id}
        self.dynamic_mocap_ids: dict[int, int] = {}
        for index, obstacle in enumerate(self.obstacles):
            if obstacle["type"] == "dynamic":
                body_id = mujoco.mj_name2id(
                    self.model, mujoco.mjtObj.mjOBJ_BODY, f"obstacle_{index}"
                )
                self.dynamic_mocap_ids[index] = int(self.model.body_mocapid[body_id])
        self.ghost_mocap_id: int = -1
        if include_ghost_drone:
            ghost_body_id = mujoco.mj_name2id(self.model, mujoco.mjtObj.mjOBJ_BODY, "cf2_ghost")
            self.ghost_mocap_id = int(self.model.body_mocapid[ghost_body_id])
            if self.ghost_mocap_id < 0:
                raise RuntimeError("Failed to bind cf2_ghost mocap body")
        self._last_step_contacts: tuple[bool, bool, bool] = (False, False, False)

        self.reset(x0_vals)

    def set_ghost_pose(self, pos_xyz, quat_wxyz) -> None:
        """Update visual-only ghost Crazyflie 2 pose without affecting physics."""
        if self.ghost_mocap_id < 0:
            return
        pos = np.asarray(pos_xyz, dtype=float).reshape(3)
        q = np.asarray(quat_wxyz, dtype=float).reshape(4)
        qn = float(np.linalg.norm(q))
        q_unit = (q / qn) if qn > 1e-12 else np.array([1.0, 0.0, 0.0, 0.0], dtype=float)
        self.data.mocap_pos[self.ghost_mocap_id] = pos
        self.data.mocap_quat[self.ghost_mocap_id] = q_unit
        self.mujoco.mj_kinematics(self.model, self.data)

    def _update_dynamic_obstacles(self, time_s: float) -> None:
        for index, mocap_id in self.dynamic_mocap_ids.items():
            self.data.mocap_pos[mocap_id] = obstacle_pos_at(self.obstacles[index], time_s)

    def sync_kinematics_at(self, time_s: float) -> None:
        """Synchronize dynamic obstacle mocap poses & forward geom kinematics before raycasting."""
        self._update_dynamic_obstacles(float(time_s))
        self.mujoco.mj_kinematics(self.model, self.data)

    def reset(self, x0_vals) -> None:
        """Reset the same model/data pair without reopening the native viewer."""
        self.mujoco.mj_resetData(self.model, self.data)
        quaternion = quat_from_euler(
            x0_vals.get("roll", 0.0),
            x0_vals.get("pitch", 0.0),
            x0_vals.get("yaw", 0.0),
        )
        self.data.qpos[:3] = [x0_vals["x"], x0_vals["y"], x0_vals["z"]]
        self.data.qpos[3:7] = quaternion
        self.data.qvel[:] = 0.0
        if self.ghost_mocap_id >= 0:
            self.data.mocap_pos[self.ghost_mocap_id] = [x0_vals["x"], x0_vals["y"], x0_vals["z"]]
            self.data.mocap_quat[self.ghost_mocap_id] = quaternion
        self._update_dynamic_obstacles(0.0)
        self.mujoco.mj_forward(self.model, self.data)
        self._last_step_contacts = (False, False, False)

    def set_state_13(
        self,
        state_13: np.ndarray,
        *,
        obstacle_positions: np.ndarray | None = None,
    ) -> None:
        """Set a recorded state for deterministic viewer replay."""
        state = np.asarray(state_13, dtype=float).reshape(13)
        self.data.qpos[:3] = state[:3]
        self.data.qvel[:3] = state[3:6]
        self.data.qpos[3:7] = state[6:10]
        self.data.qvel[3:6] = state[10:13]
        if obstacle_positions is not None:
            positions = np.asarray(obstacle_positions, dtype=float).reshape(-1, 3)
            for index, mocap_id in self.dynamic_mocap_ids.items():
                self.data.mocap_pos[mocap_id] = positions[index]
        self.mujoco.mj_forward(self.model, self.data)

    def apply_control_and_step(self, control, n_substeps: int, time_s: float) -> None:
        """Apply ``[thrust_deviation, tau_x, tau_y, tau_z]`` and integrate."""
        thrust_deviation, tau_x, tau_y, tau_z = np.asarray(control, dtype=float)
        total_thrust = float(
            np.clip(M * G + thrust_deviation, 0.0, DEFAULT_QUADROTOR.max_total_thrust_n)
        )
        tau_x = float(
            np.clip(
                tau_x,
                -DEFAULT_QUADROTOR.max_roll_pitch_torque_nm,
                DEFAULT_QUADROTOR.max_roll_pitch_torque_nm,
            )
        )
        tau_y = float(
            np.clip(
                tau_y,
                -DEFAULT_QUADROTOR.max_roll_pitch_torque_nm,
                DEFAULT_QUADROTOR.max_roll_pitch_torque_nm,
            )
        )
        tau_z = float(
            np.clip(
                tau_z,
                -DEFAULT_QUADROTOR.max_yaw_torque_nm,
                DEFAULT_QUADROTOR.max_yaw_torque_nm,
            )
        )
        obs_any, gnd_any, wall_any = False, False, False
        disturbance = self.data.xfrc_applied[self.quad_id].copy()
        for substep in range(int(n_substeps)):
            t = time_s + substep * float(self.model.opt.timestep)
            self._update_dynamic_obstacles(t)
            rotation = self.data.xmat[self.quad_id].reshape(3, 3)
            body_thrust = np.array([0.0, 0.0, total_thrust])
            body_torque = np.array([tau_x, tau_y, tau_z])
            self.data.xfrc_applied[self.quad_id, :3] = rotation @ body_thrust + disturbance[:3]
            self.data.xfrc_applied[self.quad_id, 3:6] = rotation @ body_torque + disturbance[3:6]
            self.mujoco.mj_step(self.model, self.data)
            oh, gh, wh = self._check_raw_contacts_detailed()
            obs_any |= oh
            gnd_any |= gh
            wall_any |= wh
        self.data.xfrc_applied[self.quad_id] = 0.0
        self._last_step_contacts = (obs_any, gnd_any, wall_any)

    def get_state_13(self):
        """Return ``[p_world, v_world, q_wxyz, omega_body]`` as a column vector."""
        position = self.data.qpos[:3].copy()
        quaternion = self.data.qpos[3:7].copy()
        velocity_world = self.data.qvel[:3].copy()
        omega_body = self.data.qvel[3:6].copy()
        return np.concatenate([position, velocity_world, quaternion, omega_body]).reshape(-1, 1)

    def _check_raw_contacts_detailed(self) -> tuple[bool, bool, bool]:
        obs_hit, gnd_hit, wall_hit = False, False, False
        for index in range(self.data.ncon):
            contact = self.data.contact[index]
            pair = {int(contact.geom1), int(contact.geom2)}
            if not pair.intersection(self.quad_geom_ids):
                continue
            if pair.intersection(self.obstacle_geom_ids):
                obs_hit = True
            if self.ground_geom_id in pair:
                gnd_hit = True
            if pair.intersection(self.wall_geom_ids):
                wall_hit = True
        return obs_hit, gnd_hit, wall_hit

    def check_collision(self) -> bool:
        """Return true for any quadrotor contact with an obstacle, corridor wall, or the ground."""
        oh, gh, wh = self._check_raw_contacts_detailed()
        return bool(oh or gh or wh or any(self._last_step_contacts))

    def check_obstacle_collision(self) -> bool:
        """Return true only for quadrotor-to-obstacle contacts (ground/walls excluded)."""
        oh, _, _ = self._check_raw_contacts_detailed()
        return bool(oh or self._last_step_contacts[0])

    def check_ground_collision(self) -> bool:
        """Return true only for quadrotor-to-ground contacts."""
        _, gh, _ = self._check_raw_contacts_detailed()
        return bool(gh or self._last_step_contacts[1])

    def check_wall_collision(self) -> bool:
        """Return true only for quadrotor-to-corridor-wall contacts."""
        _, _, wh = self._check_raw_contacts_detailed()
        return bool(wh or self._last_step_contacts[2])

    def try_create_renderer(self):
        try:
            return self.mujoco.Renderer(self.model, height=720, width=960), None
        except Exception as exc:  # OpenGL backend varies by host
            return None, str(exc)

    def render_frame(self, renderer, camera: str = "fixed_view"):
        renderer.update_scene(self.data, camera=camera)
        return renderer.render().copy()
