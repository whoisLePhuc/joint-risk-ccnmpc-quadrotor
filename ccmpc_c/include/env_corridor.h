#ifndef ENV_CORRIDOR_H
#define ENV_CORRIDOR_H

#include "ccmpc_types.h"

#define CCMPC_SCENARIO_STANDARD 0
#define CCMPC_SCENARIO_NARROW   1
#define CCMPC_SCENARIO_CUSTOM   2   /* narrow corridor with the obstacles of env_set_custom_map */
#define CCMPC_MAP_COLS         13   /* size xyz, yaw_rad, is_dynamic, center xyz, amplitude xyz, freq_hz, phase_rad */

void env_set_scenario(int scenario_id);
int  env_get_scenario(void);
void env_set_custom_map(const double map[CCMPC_N_OBS][CCMPC_MAP_COLS]);
int  env_obs_present(int i);   /* unused rows of a custom map are parked at y < -50 */
void env_set_obs_motion_profile(int profile_id); /* 0: sinusoidal (default), 1: non-sinusoidal trapezoidal stop-and-go */
int  env_get_obs_motion_profile(void);
void env_get_obs_specs(double obs_sz[CCMPC_N_OBS][3], double obs_yaw_rad[CCMPC_N_OBS]);
void env_get_obs_is_dynamic(int is_dynamic[CCMPC_N_OBS]);
void env_get_obs_pos_true(double t, double obs_pos[CCMPC_N_OBS][3]);
void env_get_goal_state(double goal_state[7]);
void env_get_start_state(double x0[CCMPC_NX]);
void env_get_corridor_bounds(double bounds[6]);

double obb_signed_distance_and_normal(
    const double p[3],
    const double obs_center[3],
    const double obs_sz[3],
    double cy, double sy,
    double n_world[3]
);

double obb_signed_distance(
    const double p[3],
    const double obs_center[3],
    const double obs_sz[3],
    double cy, double sy
);

void env_compute_clearance_vec(
    const double p[3],
    double t,
    double c_vec[CCMPC_N_CLR],
    double *min_clr_out
);

#endif /* ENV_CORRIDOR_H */
