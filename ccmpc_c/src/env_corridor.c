#include "env_corridor.h"
#include "quad_dynamics.h"
#include <math.h>

static const double OBS_SZ_DATA[CCMPC_N_OBS][3] = {
    {0.48, 0.48, 2.60}, /* O1  */
    {0.48, 0.48, 2.60}, /* O2  */
    {0.46, 0.46, 2.60}, /* O3  */
    {0.48, 0.48, 2.60}, /* O4  */
    {0.44, 0.44, 2.20}, /* O5  */
    {0.64, 0.42, 0.46}, /* O6  */
    {0.46, 0.46, 2.60}, /* O7  */
    {0.48, 0.48, 2.60}, /* O8  */
    {0.48, 0.48, 2.60}, /* O9  */
    {0.48, 0.48, 2.60}, /* O10 */
    {0.66, 0.42, 0.44}, /* O11 */
    {0.54, 0.54, 2.60}, /* O12 */
    {0.48, 0.48, 2.60}, /* O13 */
    {0.48, 0.48, 2.60}, /* O14 */
    {0.44, 0.44, 2.20}, /* O15 */
    {0.46, 0.46, 2.60}, /* O16 */
    {0.48, 0.48, 2.60}, /* O17 */
    {0.66, 0.42, 0.44}, /* O18 */
    {0.48, 0.48, 2.60}, /* O19 */
    {0.48, 0.48, 2.60}  /* O20 */
};

static const double OBS_YAW_DEG_DATA[CCMPC_N_OBS] = {
     12.0, -12.0, -18.0,  20.0,   0.0,
      0.0,  22.0, -25.0,  15.0, -15.0,
      0.0,  45.0, -15.0,  15.0,   0.0,
     30.0, -30.0,   0.0, -12.0,  12.0
};

static const int OBS_IS_DYNAMIC_DATA[CCMPC_N_OBS] = {
    0, 0, 0, 0, 1,
    1, 0, 0, 0, 0,
    1, 0, 0, 0, 1,
    0, 0, 1, 0, 0
};

static int g_env_scenario = CCMPC_SCENARIO_STANDARD;
static double g_map[CCMPC_N_OBS][CCMPC_MAP_COLS];
static int g_obs_motion_profile = 0;

void env_set_obs_motion_profile(int profile_id) {
    g_obs_motion_profile = (profile_id == 1) ? 1 : 0;
}

int env_get_obs_motion_profile(void) {
    return g_obs_motion_profile;
}

static double obs_wave(double phase_rad) {
    if (g_obs_motion_profile == 0) {
        return sin(phase_rad);
    }
    /* Non-sinusoidal out-of-model profile: asymmetric trapezoidal stop-and-go piecewise-linear wave
       with sharp velocity corners and asymmetric dwell plateaus (bounds [-1, +1]) */
    {
        double cyc = phase_rad / (2.0 * CCMPC_PI);
        double u = cyc - floor(cyc);
        if (u < 0.20) {
            return -1.0;
        } else if (u < 0.55) {
            return -1.0 + 2.0 * ((u - 0.20) / 0.35);
        } else if (u < 0.70) {
            return 1.0;
        } else {
            return 1.0 - 2.0 * ((u - 0.70) / 0.30);
        }
    }
}

void env_set_scenario(int scenario_id) {
    g_env_scenario = (scenario_id == CCMPC_SCENARIO_NARROW || scenario_id == CCMPC_SCENARIO_CUSTOM)
        ? scenario_id
        : CCMPC_SCENARIO_STANDARD;
}

void env_set_custom_map(const double map[CCMPC_N_OBS][CCMPC_MAP_COLS]) {
    int i, j;
    for (i = 0; i < CCMPC_N_OBS; ++i)
        for (j = 0; j < CCMPC_MAP_COLS; ++j) g_map[i][j] = map[i][j];
}

int env_obs_present(int i) {
    return g_env_scenario != CCMPC_SCENARIO_CUSTOM || g_map[i][6] > -50.0;
}

int env_get_scenario(void) {
    return g_env_scenario;
}

static const double OBS_SZ_NARROW[CCMPC_N_OBS][3] = {
    {0.48, 0.48, 2.40}, /* O1  static */
    {0.48, 0.48, 2.40}, /* O2  static */
    {0.48, 0.48, 2.40}, /* O3  static */
    {0.44, 0.44, 2.10}, /* O4  dynamic_x */
    {0.44, 0.44, 2.10}, /* O5  dynamic_x */
    {0.58, 0.40, 0.44}, /* O6  dynamic_z */
    {0.56, 0.42, 0.46}, /* O7  dynamic_z */
    {0.44, 0.44, 2.10}, /* O8  dynamic_x */
    {0.50, 0.50, 2.40}, /* O9  static */
    {0.50, 0.50, 2.40}, /* O10 static */
    {0.62, 0.40, 0.42}, /* O11 dynamic_z */
    {0.54, 0.54, 2.40}, /* O12 static 45deg */
    {0.56, 0.42, 0.46}, /* O13 dynamic_z */
    {0.56, 0.42, 0.46}, /* O14 dynamic_z */
    {0.44, 0.44, 2.10}, /* O15 dynamic_x */
    {0.56, 0.42, 0.46}, /* O16 dynamic_z */
    {0.44, 0.44, 2.10}, /* O17 dynamic_x */
    {0.60, 0.40, 0.42}, /* O18 dynamic_z */
    {0.50, 0.50, 2.40}, /* O19 static */
    {0.50, 0.50, 2.40}  /* O20 static */
};

static const double OBS_YAW_DEG_NARROW[CCMPC_N_OBS] = {
     12.0, -12.0, -15.0,   0.0,   0.0,
      0.0,   0.0,   0.0,  15.0, -15.0,
      0.0,  45.0,   0.0,   0.0,   0.0,
      0.0,   0.0,   0.0, -10.0,  10.0
};

static const int OBS_IS_DYNAMIC_NARROW[CCMPC_N_OBS] = {
    0, 0, 0, 1, 1,
    1, 1, 1, 0, 0,
    1, 0, 1, 1, 1,
    1, 1, 1, 0, 0
};

void env_get_obs_specs(double obs_sz[CCMPC_N_OBS][3], double obs_yaw_rad[CCMPC_N_OBS]) {
    int i, j;
    if (g_env_scenario == CCMPC_SCENARIO_CUSTOM) {
        for (i = 0; i < CCMPC_N_OBS; ++i) {
            for (j = 0; j < 3; ++j) obs_sz[i][j] = g_map[i][j];
            obs_yaw_rad[i] = g_map[i][3];
        }
        return;
    }
    if (g_env_scenario == CCMPC_SCENARIO_NARROW) {
        for (i = 0; i < CCMPC_N_OBS; ++i) {
            for (j = 0; j < 3; ++j) obs_sz[i][j] = OBS_SZ_NARROW[i][j];
            obs_yaw_rad[i] = OBS_YAW_DEG_NARROW[i] * (CCMPC_PI / 180.0);
        }
        return;
    }
    for (i = 0; i < CCMPC_N_OBS; ++i) {
        for (j = 0; j < 3; ++j) obs_sz[i][j] = OBS_SZ_DATA[i][j];
        obs_yaw_rad[i] = OBS_YAW_DEG_DATA[i] * (CCMPC_PI / 180.0);
    }
}

void env_get_obs_is_dynamic(int is_dynamic[CCMPC_N_OBS]) {
    int i;
    if (g_env_scenario == CCMPC_SCENARIO_CUSTOM) {
        for (i = 0; i < CCMPC_N_OBS; ++i) is_dynamic[i] = (g_map[i][4] != 0.0);
        return;
    }
    if (g_env_scenario == CCMPC_SCENARIO_NARROW) {
        for (i = 0; i < CCMPC_N_OBS; ++i) {
            is_dynamic[i] = OBS_IS_DYNAMIC_NARROW[i];
        }
        return;
    }
    for (i = 0; i < CCMPC_N_OBS; ++i) {
        is_dynamic[i] = OBS_IS_DYNAMIC_DATA[i];
    }
}

void env_get_obs_pos_true(double t, double obs_pos[CCMPC_N_OBS][3]) {
    if (g_env_scenario == CCMPC_SCENARIO_CUSTOM) {
        int i, j;
        for (i = 0; i < CCMPC_N_OBS; ++i) {
            double w = obs_wave(2.0 * CCMPC_PI * g_map[i][11] * t + g_map[i][12]);
            for (j = 0; j < 3; ++j) obs_pos[i][j] = g_map[i][5 + j] + g_map[i][8 + j] * w;
        }
        return;
    }
    if (g_env_scenario == CCMPC_SCENARIO_NARROW) {
        double deg2rad = CCMPC_PI / 180.0;
        obs_pos[0][0]  = -0.96; obs_pos[0][1]  =  1.95; obs_pos[0][2]  = 1.25;
        obs_pos[1][0]  =  0.96; obs_pos[1][1]  =  1.95; obs_pos[1][2]  = 1.25;
        obs_pos[2][0]  = -0.92; obs_pos[2][1]  =  3.45; obs_pos[2][2]  = 1.25;
        obs_pos[3][0]  = -0.04 + 0.45 * obs_wave(2.0 * CCMPC_PI * 0.26 * t + 45.0 * deg2rad);
        obs_pos[3][1]  =  4.15; obs_pos[3][2]  =  1.20;
        obs_pos[4][0]  =  0.15 + 0.60 * obs_wave(2.0 * CCMPC_PI * 0.28 * t);
        obs_pos[4][1]  =  5.50; obs_pos[4][2]  =  1.20;
        obs_pos[5][0]  = -0.94; obs_pos[5][1]  =  6.45;
        obs_pos[5][2]  =  1.25 + 0.44 * obs_wave(2.0 * CCMPC_PI * 0.35 * t);
        obs_pos[6][0]  =  0.88; obs_pos[6][1]  =  7.55;
        obs_pos[6][2]  =  1.25 + 0.42 * obs_wave(2.0 * CCMPC_PI * 0.34 * t + 120.0 * deg2rad);
        obs_pos[7][0]  =  0.04 + 0.48 * obs_wave(2.0 * CCMPC_PI * 0.30 * t + 180.0 * deg2rad);
        obs_pos[7][1]  =  8.25; obs_pos[7][2]  =  1.20;
        obs_pos[8][0]  = -0.95; obs_pos[8][1]  =  9.70; obs_pos[8][2]  = 1.25;
        obs_pos[9][0]  =  0.95; obs_pos[9][1]  =  9.70; obs_pos[9][2]  = 1.25;
        obs_pos[10][0] =  0.00; obs_pos[10][1] = 10.90;
        obs_pos[10][2] =  1.25 + 0.45 * obs_wave(2.0 * CCMPC_PI * 0.38 * t);
        obs_pos[11][0] =  0.00; obs_pos[11][1] = 12.30; obs_pos[11][2] = 1.25;
        obs_pos[12][0] = -0.88; obs_pos[12][1] = 13.75;
        obs_pos[12][2] =  1.25 + 0.42 * obs_wave(2.0 * CCMPC_PI * 0.36 * t + 60.0 * deg2rad);
        obs_pos[13][0] =  0.88; obs_pos[13][1] = 13.75;
        obs_pos[13][2] =  1.25 + 0.42 * obs_wave(2.0 * CCMPC_PI * 0.36 * t + 240.0 * deg2rad);
        obs_pos[14][0] = -0.15 + 0.60 * obs_wave(2.0 * CCMPC_PI * 0.30 * t + 90.0 * deg2rad);
        obs_pos[14][1] = 15.10; obs_pos[14][2] =  1.20;
        obs_pos[15][0] = -0.88; obs_pos[15][1] = 16.40;
        obs_pos[15][2] =  1.25 + 0.40 * obs_wave(2.0 * CCMPC_PI * 0.33 * t + 90.0 * deg2rad);
        obs_pos[16][0] = -0.02 + 0.50 * obs_wave(2.0 * CCMPC_PI * 0.29 * t + 210.0 * deg2rad);
        obs_pos[16][1] = 17.10; obs_pos[16][2] =  1.20;
        obs_pos[17][0] =  0.40; obs_pos[17][1] = 18.45;
        obs_pos[17][2] =  1.25 + 0.44 * obs_wave(2.0 * CCMPC_PI * 0.40 * t);
        obs_pos[18][0] = -0.95; obs_pos[18][1] = 19.95; obs_pos[18][2] = 1.25;
        obs_pos[19][0] =  0.95; obs_pos[19][1] = 19.95; obs_pos[19][2] = 1.25;
        return;
    }
    obs_pos[0][0]  = -1.18; obs_pos[0][1]  =  2.40; obs_pos[0][2]  = 1.30;
    obs_pos[1][0]  =  1.18; obs_pos[1][1]  =  2.40; obs_pos[1][2]  = 1.30;
    obs_pos[2][0]  = -1.20; obs_pos[2][1]  =  4.55; obs_pos[2][2]  = 1.30;
    obs_pos[3][0]  = -0.02; obs_pos[3][1]  =  5.20; obs_pos[3][2]  = 1.30;
    obs_pos[4][0]  =  0.25 + 0.85 * sin(2.0 * CCMPC_PI * 0.24 * t);
    obs_pos[4][1]  =  7.25; obs_pos[4][2]  =  1.25;
    obs_pos[5][0]  = -1.22; obs_pos[5][1]  =  8.05;
    obs_pos[5][2]  =  1.35 + 0.48 * sin(2.0 * CCMPC_PI * 0.32 * t);
    obs_pos[6][0]  =  1.20; obs_pos[6][1]  =  9.75; obs_pos[6][2]  = 1.30;
    obs_pos[7][0]  =  0.02; obs_pos[7][1]  = 10.40; obs_pos[7][2]  = 1.30;
    obs_pos[8][0]  = -1.12; obs_pos[8][1]  = 12.60; obs_pos[8][2]  = 1.30;
    obs_pos[9][0]  =  1.06; obs_pos[9][1]  = 12.60; obs_pos[9][2]  = 1.30;
    obs_pos[10][0] = -0.03; obs_pos[10][1] = 13.85;
    obs_pos[10][2] =  1.35 + 0.50 * sin(2.0 * CCMPC_PI * 0.35 * t);
    obs_pos[11][0] =  0.00; obs_pos[11][1] = 15.85; obs_pos[11][2] = 1.30;
    obs_pos[12][0] = -1.16; obs_pos[12][1] = 17.90; obs_pos[12][2] = 1.30;
    obs_pos[13][0] =  1.16; obs_pos[13][1] = 17.90; obs_pos[13][2] = 1.30;
    obs_pos[14][0] = -0.20 + 0.85 * sin(2.0 * CCMPC_PI * 0.28 * t + 0.5 * CCMPC_PI);
    obs_pos[14][1] = 19.40; obs_pos[14][2] =  1.25;
    obs_pos[15][0] = -1.20; obs_pos[15][1] = 21.20; obs_pos[15][2] = 1.30;
    obs_pos[16][0] = -0.02; obs_pos[16][1] = 21.85; obs_pos[16][2] = 1.30;
    obs_pos[17][0] =  0.55; obs_pos[17][1] = 23.60;
    obs_pos[17][2] =  1.35 + 0.48 * sin(2.0 * CCMPC_PI * 0.38 * t);
    obs_pos[18][0] = -1.12; obs_pos[18][1] = 25.45; obs_pos[18][2] = 1.30;
    obs_pos[19][0] =  1.12; obs_pos[19][1] = 25.45; obs_pos[19][2] = 1.30;
}

void env_get_goal_state(double goal_state[7]) {
    double c = cos(CCMPC_PI / 4.0);
    goal_state[0] = 0.0;
    goal_state[1] = (g_env_scenario != CCMPC_SCENARIO_STANDARD) ? 22.0 : 28.0;
    goal_state[2] = (g_env_scenario != CCMPC_SCENARIO_STANDARD) ? 1.25 : 1.35;
    goal_state[3] = c;
    goal_state[4] = 0.0;
    goal_state[5] = 0.0;
    goal_state[6] = c;
}

void env_get_start_state(double x0[CCMPC_NX]) {
    double c = cos(CCMPC_PI / 4.0);
    int i;
    for (i = 0; i < CCMPC_NX; ++i) x0[i] = 0.0;
    x0[0] =  0.0;
    x0[1] = -0.8;
    x0[2] =  1.25;
    /* euler = [0, 0, 90] deg */
    x0[6] =  c;
    x0[7] =  0.0;
    x0[8] =  0.0;
    x0[9] =  c;
    ccmpc_quat_norm(&x0[6]);
}

void env_get_corridor_bounds(double bounds[6]) {
    if (g_env_scenario != CCMPC_SCENARIO_STANDARD) {
        bounds[0] = -1.62; bounds[1] =  1.62;
        bounds[2] = -1.50; bounds[3] = 23.50;
        bounds[4] =  0.00; bounds[5] =  2.55;
        return;
    }
    bounds[0] = -2.00; bounds[1] =  2.00;
    bounds[2] = -1.50; bounds[3] = 29.50;
    bounds[4] =  0.00; bounds[5] =  2.80;
}

double obb_signed_distance(
    const double p[3],
    const double obs_center[3],
    const double obs_sz[3],
    double cy, double sy
) {
    double dpx = p[0] - obs_center[0];
    double dpy = p[1] - obs_center[1];
    double dpz = p[2] - obs_center[2];
    double plx =  cy * dpx + sy * dpy;
    double ply = -sy * dpx + cy * dpy;
    double plz = dpz;
    double qx = fabs(plx) - 0.5 * obs_sz[0];
    double qy = fabs(ply) - 0.5 * obs_sz[1];
    double qz = fabs(plz) - 0.5 * obs_sz[2];
    double ox = qx > 0.0 ? qx : 0.0;
    double oy = qy > 0.0 ? qy : 0.0;
    double oz = qz > 0.0 ? qz : 0.0;
    double maxq = qx > qy ? qx : qy;
    if (qz > maxq) maxq = qz;
    return sqrt(ox*ox + oy*oy + oz*oz) + (maxq < 0.0 ? maxq : 0.0);
}

double obb_signed_distance_and_normal(
    const double p[3],
    const double obs_center[3],
    const double obs_sz[3],
    double cy, double sy,
    double n_world[3]
) {
    double dpx = p[0] - obs_center[0];
    double dpy = p[1] - obs_center[1];
    double dpz = p[2] - obs_center[2];
    double pl[3], hb[3], q[3], cl[3], nl[3];
    double ox, oy, oz, maxq, d_box, nn;

    pl[0] =  cy * dpx + sy * dpy;
    pl[1] = -sy * dpx + cy * dpy;
    pl[2] = dpz;
    hb[0] = 0.5 * obs_sz[0];
    hb[1] = 0.5 * obs_sz[1];
    hb[2] = 0.5 * obs_sz[2];

    q[0] = fabs(pl[0]) - hb[0];
    q[1] = fabs(pl[1]) - hb[1];
    q[2] = fabs(pl[2]) - hb[2];
    ox = q[0] > 0.0 ? q[0] : 0.0;
    oy = q[1] > 0.0 ? q[1] : 0.0;
    oz = q[2] > 0.0 ? q[2] : 0.0;
    maxq = q[0] > q[1] ? q[0] : q[1];
    if (q[2] > maxq) maxq = q[2];
    d_box = sqrt(ox*ox + oy*oy + oz*oz) + (maxq < 0.0 ? maxq : 0.0);

    cl[0] = ccmpc_clamp(pl[0], -hb[0], hb[0]);
    cl[1] = ccmpc_clamp(pl[1], -hb[1], hb[1]);
    cl[2] = ccmpc_clamp(pl[2], -hb[2], hb[2]);
    nl[0] = pl[0] - cl[0];
    nl[1] = pl[1] - cl[1];
    nl[2] = pl[2] - cl[2];
    nn = ccmpc_norm3(nl);
    if (nn > 1e-6) {
        nl[0] /= nn; nl[1] /= nn; nl[2] /= nn;
    } else {
        double m0 = hb[0] - fabs(pl[0]);
        double m1 = hb[1] - fabs(pl[1]);
        double m2 = hb[2] - fabs(pl[2]);
        int ax = 0;
        if (m1 < m0) { m0 = m1; ax = 1; }
        if (m2 < m0) { ax = 2; }
        nl[0] = 0.0; nl[1] = 0.0; nl[2] = 0.0;
        nl[ax] = (pl[ax] >= 0.0) ? 1.0 : -1.0;
    }

    n_world[0] = cy * nl[0] - sy * nl[1];
    n_world[1] = sy * nl[0] + cy * nl[1];
    n_world[2] = nl[2];
    return d_box;
}

void env_compute_clearance_vec(
    const double p[3],
    double t,
    double c_vec[CCMPC_N_CLR],
    double *min_clr_out
) {
    double obs_pos[CCMPC_N_OBS][3];
    double obs_sz[CCMPC_N_OBS][3];
    double obs_yaw[CCMPC_N_OBS];
    double b[6];
    double min_c = 1.0e9;
    int i;

    env_get_obs_pos_true(t, obs_pos);
    env_get_obs_specs(obs_sz, obs_yaw);
    env_get_corridor_bounds(b);
    for (i = 0; i < CCMPC_N_OBS; ++i) {
        c_vec[i] = obb_signed_distance(p, obs_pos[i], obs_sz[i],
                                       cos(obs_yaw[i]), sin(obs_yaw[i])) - CCMPC_DRONE_R;
    }
    c_vec[CCMPC_N_OBS + 0] = p[0] - b[0] - CCMPC_DRONE_R;
    c_vec[CCMPC_N_OBS + 1] = b[1] - p[0] - CCMPC_DRONE_R;
    c_vec[CCMPC_N_OBS + 2] = p[1] - b[2] - CCMPC_DRONE_R;
    c_vec[CCMPC_N_OBS + 3] = b[3] - p[1] - CCMPC_DRONE_R;
    c_vec[CCMPC_N_OBS + 4] = p[2] - b[4] - CCMPC_DRONE_R;
    c_vec[CCMPC_N_OBS + 5] = b[5] - p[2] - CCMPC_DRONE_R;

    for (i = 0; i < CCMPC_N_CLR; ++i) {
        if (c_vec[i] < min_c) min_c = c_vec[i];
    }
    if (min_clr_out) *min_clr_out = min_c;
}
