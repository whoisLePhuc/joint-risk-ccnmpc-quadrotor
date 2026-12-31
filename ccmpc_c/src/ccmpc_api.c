#include "ccmpc_api.h"
#include "env_corridor.h"
#include "quad_dynamics.h"
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <windows.h>
#else
  #include <time.h>
#endif

CCMPC_API double ccmpc_now_ms(void) {
#ifdef _WIN32
    static LARGE_INTEGER freq;
    static int init = 0;
    LARGE_INTEGER cnt;
    if (!init) {
        QueryPerformanceFrequency(&freq);
        init = 1;
    }
    QueryPerformanceCounter(&cnt);
    return 1000.0 * (double)cnt.QuadPart / (double)freq.QuadPart;
#else
    return 1000.0 * (double)clock() / (double)CLOCKS_PER_SEC;
#endif
}

CCMPC_API CcmpcController* ccmpc_create(void) {
    CcmpcController *ctrl = (CcmpcController*)calloc(1, sizeof(CcmpcController));
    double obs0[CCMPC_N_OBS][3];
    if (!ctrl) return NULL;
    ctrl->smc_enabled = 1;
    joint_nmpc_init(&ctrl->nmpc);
    env_get_start_state(ctrl->x_start);
    env_get_goal_state(ctrl->goal_state);
    env_get_obs_pos_true(0.0, obs0);
    ccmpc_reset(ctrl, ctrl->x_start, &obs0[0][0]);
    return ctrl;
}

CCMPC_API void ccmpc_destroy(CcmpcController *ctrl) {
    if (ctrl) free(ctrl);
}

CCMPC_API void ccmpc_set_risk_mode(CcmpcController *ctrl, int risk_mode) {
    if (!ctrl) return;
    if (risk_mode == CCMPC_RISK_MODE_UNIFORM) {
        ctrl->nmpc.risk_mode = CCMPC_RISK_MODE_UNIFORM;
    } else if (risk_mode == CCMPC_RISK_MODE_IRA || risk_mode == CCMPC_RISK_MODE_SUM) {
        ctrl->nmpc.risk_mode = risk_mode;
    } else {
        ctrl->nmpc.risk_mode = CCMPC_RISK_MODE_OPTIMIZED;
    }
}

CCMPC_API int ccmpc_get_risk_mode(const CcmpcController *ctrl) {
    if (!ctrl) return CCMPC_RISK_MODE_OPTIMIZED;
    return ctrl->nmpc.risk_mode;
}

CCMPC_API void ccmpc_set_smc_enabled(CcmpcController *ctrl, int enabled) {
    if (!ctrl) return;
    ctrl->smc_enabled = enabled ? 1 : 0;
}

CCMPC_API int ccmpc_get_smc_enabled(const CcmpcController *ctrl) {
    if (!ctrl) return 1;
    return ctrl->smc_enabled;
}

CCMPC_API void ccmpc_reset(CcmpcController *ctrl,
                           const double *x0_13,
                           const double *obs0_20x3) {
    double x0[CCMPC_NX];
    double obs0[CCMPC_N_OBS][3];
    int saved_mode;
    int saved_smc;
    int saved_oracle;
    int saved_pred_model;
    double saved_dmax;
    int saved_apf, saved_hom, saved_fov, saved_prob, saved_dist;
    int saved_al, saved_fg, saved_psf_h;
    double saved_cw, saved_rho_scale, saved_lane_scale, saved_hold;
    int saved_switch, saved_goff;
    double saved_keep;
    int saved_filter_test;
    int i, j;
    if (!ctrl) return;
    saved_mode = ctrl->nmpc.risk_mode;
    saved_smc = ctrl->smc_enabled;
    saved_oracle = ctrl->oracle_pred_enabled;
    saved_pred_model = ctrl->perc.pred_model;
    saved_dmax = ctrl->nmpc.delta_max_override;
    saved_apf = ctrl->nmpc.enable_apf;
    saved_hom = ctrl->nmpc.enable_homotopy;
    saved_fov = ctrl->nmpc.enable_fov;
    saved_prob = ctrl->nmpc.enable_prob_penalty;
    saved_dist = ctrl->nmpc.enable_dist_penalty;
    saved_al = ctrl->nmpc.enable_al;
    saved_fg = ctrl->nmpc.enable_feas_gate;
    saved_psf_h = ctrl->nmpc.psf_horizon_steps;
    saved_cw = ctrl->nmpc.core_weight_override;
    saved_rho_scale = ctrl->nmpc.rho_scale;
    saved_lane_scale = ctrl->nmpc.lane_scale;
    saved_hold = ctrl->nmpc.guide_hold_s;
    saved_switch = ctrl->nmpc.guide_switch;
    saved_keep = ctrl->nmpc.guide_keep;
    saved_goff = ctrl->nmpc.guide_off;
    saved_filter_test = ctrl->nmpc.filter_test;
    if (x0_13) {
        for (i = 0; i < CCMPC_NX; ++i) x0[i] = x0_13[i];
    } else {
        env_get_start_state(x0);
    }
    if (obs0_20x3) {
        for (i = 0; i < CCMPC_N_OBS; ++i) {
            for (j = 0; j < 3; ++j) obs0[i][j] = obs0_20x3[i*3 + j];
        }
    } else {
        env_get_obs_pos_true(0.0, obs0);
    }
    env_get_goal_state(ctrl->goal_state);
    memset(ctrl->u_prev, 0, sizeof(ctrl->u_prev));
    memset(&ctrl->horizon, 0, sizeof(ctrl->horizon));
    for (i = 0; i < CCMPC_K_SLOTS; ++i) ctrl->horizon.slot_track_id[i] = -1;
    ctrl->step_count = 0;
    perception_init(&ctrl->perc, x0, obs0);
    joint_nmpc_init(&ctrl->nmpc);
    ctrl->nmpc.risk_mode = saved_mode;
    ctrl->nmpc.delta_max_override = saved_dmax;
    ctrl->nmpc.enable_apf = saved_apf;
    ctrl->nmpc.enable_homotopy = saved_hom;
    ctrl->nmpc.enable_fov = saved_fov;
    ctrl->nmpc.enable_prob_penalty = saved_prob;
    ctrl->nmpc.enable_dist_penalty = saved_dist;
    ctrl->nmpc.enable_al = saved_al;
    ctrl->nmpc.enable_feas_gate = saved_fg;
    ctrl->nmpc.psf_horizon_steps = saved_psf_h;
    ctrl->nmpc.core_weight_override = saved_cw;
    ctrl->nmpc.rho_scale = saved_rho_scale;
    ctrl->nmpc.lane_scale = saved_lane_scale;
    ctrl->nmpc.guide_hold_s = saved_hold;
    ctrl->nmpc.guide_switch = saved_switch;
    ctrl->nmpc.guide_keep = saved_keep;
    ctrl->nmpc.guide_off = saved_goff;
    ctrl->nmpc.filter_test = saved_filter_test;
    ctrl->smc_enabled = saved_smc;
    ctrl->oracle_pred_enabled = saved_oracle;
    ctrl->perc.pred_model = saved_pred_model;
    smc_init(&ctrl->smc, x0);
}

extern void joint_nmpc_enforce_post_smc_feasibility(
    CcmpcNmpcState *st,
    const CcmpcHorizonContext *hctx,
    const double x_hat[CCMPC_NX],
    const double u_nmpc[CCMPC_NU],
    double u_cmd[CCMPC_NU],
    double x_ref_next[CCMPC_NX],
    double *sum_actual_risk_io,
    int *is_safe_io
);

CCMPC_API void ccmpc_step(CcmpcController *ctrl,
                          const double *x_true_13,
                          const double *obs_pos_true_20x3,
                          CcmpcStepOutput *out) {
    double obs_pos[CCMPC_N_OBS][3];
    double seed_states[CCMPC_STEPS][CCMPC_NX];
    double dt_p;
    int i, j, slot_idx;
    if (!ctrl || !x_true_13 || !obs_pos_true_20x3 || !out) return;

    memset(out, 0, sizeof(*out));
    for (i = 0; i < CCMPC_N_OBS; ++i) {
        for (j = 0; j < 3; ++j) obs_pos[i][j] = obs_pos_true_20x3[i*3 + j];
    }

    dt_p = (ctrl->step_count == 0) ? 0.0 : CCMPC_MPC_DT;

    /* Stage 2: 12D Vehicle ESEKF + Known-at-t=0 6D CV KF Obstacle Beliefs */
    vehicle_esekf_step(&ctrl->perc, x_true_13, ctrl->u_prev);
    perception_step_known_obs(&ctrl->perc, obs_pos, dt_p);

    /* Stage 3: Build Rollout Seed + Horizon Vehicle/Obstacle Covariance & Top-K Selection */
    joint_nmpc_build_seed_states(&ctrl->nmpc, ctrl->perc.x_hat, ctrl->goal_state, seed_states);
    horizon_predict_and_project(ctrl->perc.beliefs, ctrl->perc.n_beliefs,
                                ctrl->perc.x_hat, ctrl->perc.P_veh,
                                seed_states, ctrl->horizon.slot_track_id,
                                &ctrl->horizon);

    /* Diagnostic Oracle Prediction: replace ONLY predicted obstacle mean with exact future position */
    if (ctrl->oracle_pred_enabled) {
        double t_cur = (double)ctrl->step_count * CCMPC_MPC_DT;
        double obs_fut[CCMPC_N_OBS][3];
        int k_or, s_or;
        for (k_or = 0; k_or < CCMPC_STEPS; ++k_or) {
            env_get_obs_pos_true(t_cur + (double)k_or * CCMPC_MPC_DT, obs_fut);
            for (s_or = 0; s_or < CCMPC_K_SLOTS; ++s_or) {
                int tid = ctrl->horizon.slot_track_id[s_or];
                if (ctrl->horizon.slot_active[s_or] && tid >= 1 && tid <= CCMPC_N_OBS) {
                    ctrl->horizon.slot_pred[s_or][k_or][0] = obs_fut[tid - 1][0];
                    ctrl->horizon.slot_pred[s_or][k_or][1] = obs_fut[tid - 1][1];
                    ctrl->horizon.slot_pred[s_or][k_or][2] = obs_fut[tid - 1][2];
                }
            }
        }
    }

    /* Stage 4: Joint NMPC with Linearized 5-Plane FOV, Tilt, & Optimized / Uniform */
    joint_nmpc_step(&ctrl->nmpc, ctrl->goal_state, &ctrl->horizon, ctrl->perc.x_hat,
                    out->u_nmpc, out->x_ref_next,
                    out->slot_delta_crit, out->slot_r_safe_crit, out->slot_sigma_w_crit,
                    &out->budget_used, &out->sum_actual_risk, &out->fov_max_viol_m,
                    &out->is_safe, &out->solve_time_ms);

    /* Stage 5: 6-DOF Quaternion SMC Attitude/Thrust Tracker (optional bypass for ablation) */
    if (ctrl->smc_enabled) {
        smc_track_step(&ctrl->smc, out->u_nmpc, out->x_ref_next, ctrl->perc.x_hat,
                       out->u_cmd, &out->s_norm_smc);
    } else {
        double u_lb[4] = {CCMPC_U_LB_0, CCMPC_U_LB_RP, CCMPC_U_LB_RP, CCMPC_U_LB_YAW};
        double u_ub[4] = {CCMPC_U_UB_0, CCMPC_U_UB_RP, CCMPC_U_UB_RP, CCMPC_U_UB_YAW};
        for (j = 0; j < CCMPC_NU; ++j) {
            out->u_cmd[j] = ccmpc_clamp(out->u_nmpc[j], u_lb[j], u_ub[j]);
        }
        out->s_norm_smc = 0.0;
        /* Keep SMC reference delayed state synchronized */
        for (j = 0; j < CCMPC_NX; ++j) ctrl->smc.x_ref_prev[j] = out->x_ref_next[j];
    }

    /* Stage 5b: Unified Post-SMC Feasibility Check & Verified Dynamic-Obstacle Fallback */
    if (ctrl->nmpc.enable_feas_gate) {
        double t_fg0 = ccmpc_now_ms();
        joint_nmpc_enforce_post_smc_feasibility(
            &ctrl->nmpc, &ctrl->horizon, ctrl->perc.x_hat,
            out->u_nmpc, out->u_cmd, out->x_ref_next,
            &out->sum_actual_risk, &out->is_safe
        );
        out->solve_time_ms += (ccmpc_now_ms() - t_fg0);
        for (j = 0; j < CCMPC_NX; ++j) ctrl->smc.x_ref_prev[j] = out->x_ref_next[j];
    }

    for (j = 0; j < CCMPC_NU; ++j) ctrl->u_prev[j] = out->u_cmd[j];

    for (slot_idx = 0; slot_idx < CCMPC_K_SLOTS; ++slot_idx) {
        out->slot_active[slot_idx] = ctrl->horizon.slot_active[slot_idx];
        out->slot_track_id[slot_idx] = ctrl->horizon.slot_track_id[slot_idx];
        for (j = 0; j < 3; ++j) {
            out->slot_obs_hat[slot_idx][j] = ctrl->horizon.slot_pred[slot_idx][0][j];
            out->slot_obs_hat[slot_idx][3 + j] = ctrl->horizon.slot_vel[slot_idx][j];
            out->slot_semi_axes[slot_idx][j] = ctrl->horizon.slot_semi_axes[slot_idx][j];
        }
        if (ctrl->horizon.slot_active[slot_idx]) {
            out->n_slots_used++;
        }
    }

    for (i = 0; i < CCMPC_N_OBS; ++i) {
        out->scene_seen_mask[i] = ctrl->perc.scene_seen_mask[i];
    }

    out->n_voxels_confirmed = 0;
    out->n_tracks_total = ctrl->perc.n_beliefs;
    out->depth_min_m = 0.0;
    out->depth_max_m = 0.0;

    ctrl->step_count++;
}

CCMPC_API void ccmpc_get_obs_pos(double t, double *obs_pos_20x3) {
    double obs[CCMPC_N_OBS][3];
    int i, j;
    if (!obs_pos_20x3) return;
    env_get_obs_pos_true(t, obs);
    for (i = 0; i < CCMPC_N_OBS; ++i) {
        for (j = 0; j < 3; ++j) obs_pos_20x3[i*3 + j] = obs[i][j];
    }
}

CCMPC_API void ccmpc_get_obs_specs(double *obs_sz_20x3, double *obs_yaw_rad_20) {
    double sz[CCMPC_N_OBS][3], yaw[CCMPC_N_OBS];
    int i, j;
    env_get_obs_specs(sz, yaw);
    if (obs_sz_20x3) {
        for (i = 0; i < CCMPC_N_OBS; ++i) {
            for (j = 0; j < 3; ++j) obs_sz_20x3[i*3 + j] = sz[i][j];
        }
    }
    if (obs_yaw_rad_20) {
        for (i = 0; i < CCMPC_N_OBS; ++i) obs_yaw_rad_20[i] = yaw[i];
    }
}

CCMPC_API void ccmpc_get_clearance(const double *pos_3, double t,
                                   double *c_vec_26, double *min_clr_out) {
    double cv[CCMPC_N_CLR];
    int i;
    if (!pos_3) return;
    env_compute_clearance_vec(pos_3, t, cv, min_clr_out);
    if (c_vec_26) {
        for (i = 0; i < CCMPC_N_CLR; ++i) c_vec_26[i] = cv[i];
    }
}

CCMPC_API void ccmpc_get_goal(double *goal_state_7) {
    if (!goal_state_7) return;
    env_get_goal_state(goal_state_7);
}

CCMPC_API void ccmpc_set_scenario(int scenario_id) {
    env_set_scenario(scenario_id);
}

CCMPC_API int ccmpc_get_scenario(void) {
    return env_get_scenario();
}

CCMPC_API void ccmpc_set_delta_max(CcmpcController *ctrl, double delta_max) {
    if (!ctrl) return;
    if (delta_max > 0.0 && delta_max < 0.5) {
        ctrl->nmpc.delta_max_override = delta_max;
    } else {
        ctrl->nmpc.delta_max_override = 0.0;
    }
}

CCMPC_API double ccmpc_get_delta_max(const CcmpcController *ctrl) {
    if (!ctrl || ctrl->nmpc.delta_max_override <= 0.0) return CCMPC_DELTA_MAX;
    return ctrl->nmpc.delta_max_override;
}

CCMPC_API double ccmpc_get_kkt_residual(const CcmpcController *ctrl) {
    if (!ctrl) return 0.0;
    return ctrl->nmpc.last_kkt_residual;
}

CCMPC_API void ccmpc_set_ablation(
    CcmpcController *ctrl,
    int enable_apf,
    int enable_homotopy,
    int enable_fov,
    int enable_prob_penalty,
    int enable_dist_penalty,
    double core_weight_override
) {
    if (!ctrl) return;
    ctrl->nmpc.enable_apf = enable_apf ? 1 : 0;
    ctrl->nmpc.enable_homotopy = enable_homotopy ? 1 : 0;
    ctrl->nmpc.enable_fov = enable_fov ? 1 : 0;
    ctrl->nmpc.enable_prob_penalty = enable_prob_penalty ? 1 : 0;
    ctrl->nmpc.enable_dist_penalty = enable_dist_penalty ? 1 : 0;
    ctrl->nmpc.core_weight_override = core_weight_override;
}

CCMPC_API void ccmpc_set_al_feas(
    CcmpcController *ctrl,
    int enable_al,
    int enable_feas_gate
) {
    if (!ctrl) return;
    ctrl->nmpc.enable_al = enable_al ? 1 : 0;
    ctrl->nmpc.enable_feas_gate = enable_feas_gate ? 1 : 0;
}

CCMPC_API void ccmpc_set_psf_horizon(CcmpcController *ctrl, int psf_horizon_steps) {
    if (!ctrl) return;
    ctrl->nmpc.psf_horizon_steps = (psf_horizon_steps > 0) ? psf_horizon_steps : 0;
}

CCMPC_API void ccmpc_get_feas_diag(
    const CcmpcController *ctrl,
    double *max_indiv_cc_res,
    double *agg_risk_viol,
    double *budget_viol,
    double *kkt_res,
    int *fallback_active
) {
    if (!ctrl) return;
    if (max_indiv_cc_res) *max_indiv_cc_res = ctrl->nmpc.last_max_indiv_cc_res;
    if (agg_risk_viol) *agg_risk_viol = ctrl->nmpc.last_agg_risk_viol;
    if (budget_viol) *budget_viol = ctrl->nmpc.last_budget_viol;
    if (kkt_res) *kkt_res = ctrl->nmpc.last_kkt_residual;
    if (fallback_active) *fallback_active = ctrl->nmpc.last_fallback_active;
}

CCMPC_API void ccmpc_set_oracle_pred(CcmpcController *ctrl, int enabled) {
    if (!ctrl) return;
    ctrl->oracle_pred_enabled = enabled ? 1 : 0;
}

CCMPC_API void ccmpc_set_pred_model(CcmpcController *ctrl, int model_id) {
    if (!ctrl) return;
    ctrl->perc.pred_model = (model_id >= 0 && model_id <= 2) ? model_id : 0;
}

/* Options:
 *   total_eps    risk budget per horizon, in (0, 0.5). Shared by all controllers of the process.
 *   filter_test  0 native, 1 sum test, 2 uniform-share test (CCMPC_FILTER_TEST_*)
 *   rho_scale    >0, scale of the augmented-Lagrangian penalty
 *   guide_hold_s >=0, keep the chosen side for this long when the guidance sees no free line (0 = released behaviour)
 *   guide_switch 0/1, take another side when a hold ended without progress
 *   guide_keep   [0, 1], 0 = off: discount on the cost of the passage chosen before, when the view is blocked
 *   guide_off    1 = no guidance planner, the target is the goal
 *   lane_scale   >0, scale of the lane memory in the guidance planner
 *   sensor_seed  >0, seed of the simulated vehicle sensor noise (call after ccmpc_reset)
 * Read-only:  plan_sum_p, plan_max_p, plan_n_act, plan_ok_sum, plan_ok_share (last returned plan), gate_action
 */
CCMPC_API int ccmpc_set_option(CcmpcController *ctrl, const char *name, double value) {
    if (!ctrl || !name || !(value >= 0.0) || value > 1.0e10) return 0;
    if (strcmp(name, "total_eps") == 0) {
        if (value < 1.0e-6 || value >= 0.5) return 0;
        g_ccmpc_total_eps = value;
    } else if (strcmp(name, "filter_test") == 0) {
        if (value != 0.0 && value != 1.0 && value != 2.0) return 0;
        ctrl->nmpc.filter_test = (int)value;
    } else if (strcmp(name, "rho_scale") == 0) {
        if (value <= 0.0) return 0;
        ctrl->nmpc.rho_scale = value;
    } else if (strcmp(name, "lane_scale") == 0) {
        if (value <= 0.0) return 0;
        ctrl->nmpc.lane_scale = value;
    } else if (strcmp(name, "guide_hold_s") == 0) {
        if (value > 60.0) return 0;
        ctrl->nmpc.guide_hold_s = value;
    } else if (strcmp(name, "guide_keep") == 0) {
        if (value > 1.0) return 0;
        ctrl->nmpc.guide_keep = value;
    } else if (strcmp(name, "guide_off") == 0) {
        if (value != 0.0 && value != 1.0) return 0;
        ctrl->nmpc.guide_off = (int)value;
    } else if (strcmp(name, "guide_switch") == 0) {
        if (value != 0.0 && value != 1.0) return 0;
        ctrl->nmpc.guide_switch = (int)value;
    } else if (strcmp(name, "sensor_seed") == 0) {
        ctrl->perc.s_veh_rng = value;
    } else {
        return 0;
    }
    return 1;
}

CCMPC_API int ccmpc_get_option(const CcmpcController *ctrl, const char *name, double *value) {
    const CcmpcNmpcState *n;
    if (!ctrl || !name || !value) return 0;
    n = &ctrl->nmpc;
    if (strcmp(name, "total_eps") == 0) *value = CCMPC_TOTAL_EPS;
    else if (strcmp(name, "filter_test") == 0) *value = n->filter_test;
    else if (strcmp(name, "rho_scale") == 0) *value = (n->rho_scale > 0.0) ? n->rho_scale : 1.0;
    else if (strcmp(name, "lane_scale") == 0) *value = (n->lane_scale > 0.0) ? n->lane_scale : 1.0;
    else if (strcmp(name, "guide_hold_s") == 0) *value = n->guide_hold_s;
    else if (strcmp(name, "guide_keep") == 0) *value = n->guide_keep;
    else if (strcmp(name, "guide_off") == 0) *value = n->guide_off;
    else if (strcmp(name, "guide_switch") == 0) *value = n->guide_switch;
    else if (strcmp(name, "lane_x") == 0) *value = n->prev_lane_x;
    else if (strcmp(name, "guide_x") == 0) *value = n->guide_p[0];
    else if (strcmp(name, "guide_y") == 0) *value = n->guide_p[1];
    else if (strcmp(name, "guide_z") == 0) *value = n->guide_p[2];
    else if (strcmp(name, "plan_sum_p") == 0) *value = n->plan_sum_p;
    else if (strcmp(name, "plan_max_p") == 0) *value = n->plan_max_p;
    else if (strcmp(name, "plan_n_act") == 0) *value = n->plan_n_act;
    else if (strcmp(name, "plan_ok_sum") == 0) *value = n->plan_ok_sum;
    else if (strcmp(name, "plan_ok_share") == 0) *value = n->plan_ok_share;
    else if (strcmp(name, "gate_action") == 0) *value = n->diag_gate_action;
    else return 0;
    return 1;
}

CCMPC_API void ccmpc_set_custom_map(const double *map20x13) {
    if (map20x13) env_set_custom_map((const double (*)[CCMPC_MAP_COLS])map20x13);
}

CCMPC_API void ccmpc_get_obs_present(int *present_20, int *is_dynamic_20) {
    int dyn[CCMPC_N_OBS];
    int i;
    env_get_obs_is_dynamic(dyn);
    for (i = 0; i < CCMPC_N_OBS; ++i) {
        if (present_20) present_20[i] = env_obs_present(i);
        if (is_dynamic_20) is_dynamic_20[i] = dyn[i];
    }
}

CCMPC_API void ccmpc_get_corridor(double *bounds_6) {
    if (bounds_6) env_get_corridor_bounds(bounds_6);
}

CCMPC_API void ccmpc_set_obs_motion_profile(int profile_id) {
    env_set_obs_motion_profile(profile_id);
}

CCMPC_API void ccmpc_get_gate_diag(
    const CcmpcController *ctrl,
    double *pre_gate_cv,
    double *post_smc_cv,
    double *post_fb_cv,
    double *final_cv,
    double *pre_gate_sump,
    double *post_smc_sump,
    double *final_sump,
    int *gate_action
) {
    if (!ctrl) return;
    if (pre_gate_cv) *pre_gate_cv = ctrl->nmpc.diag_pre_gate_cv;
    if (post_smc_cv) *post_smc_cv = ctrl->nmpc.diag_post_smc_cv;
    if (post_fb_cv) *post_fb_cv = ctrl->nmpc.diag_post_fb_cv;
    if (final_cv) *final_cv = ctrl->nmpc.diag_final_cv;
    if (pre_gate_sump) *pre_gate_sump = ctrl->nmpc.diag_pre_gate_sump;
    if (post_smc_sump) *post_smc_sump = ctrl->nmpc.diag_post_smc_sump;
    if (final_sump) *final_sump = ctrl->nmpc.diag_final_sump;
    if (gate_action) *gate_action = ctrl->nmpc.diag_gate_action;
}

CCMPC_API void ccmpc_get_phase1_diag(
    const CcmpcController *ctrl,
    double *step_viol_smc_20,
    double *step_viol_nmpc_20,
    int *direct_feas_smc,
    int *direct_feas_nmpc,
    int *direct_feas_smc_tn,
    int *direct_feas_nmpc_tn,
    double *sigma_rel_diff_max
) {
    int k;
    if (!ctrl) return;
    if (step_viol_smc_20) {
        for (k = 0; k < CCMPC_HORIZON; ++k) step_viol_smc_20[k] = ctrl->nmpc.diag_step_viol_smc[k];
    }
    if (step_viol_nmpc_20) {
        for (k = 0; k < CCMPC_HORIZON; ++k) step_viol_nmpc_20[k] = ctrl->nmpc.diag_step_viol_nmpc[k];
    }
    if (direct_feas_smc) *direct_feas_smc = ctrl->nmpc.diag_direct_feas_smc;
    if (direct_feas_nmpc) *direct_feas_nmpc = ctrl->nmpc.diag_direct_feas_nmpc;
    if (direct_feas_smc_tn) *direct_feas_smc_tn = ctrl->nmpc.diag_direct_feas_smc_tn;
    if (direct_feas_nmpc_tn) *direct_feas_nmpc_tn = ctrl->nmpc.diag_direct_feas_nmpc_tn;
    if (sigma_rel_diff_max) *sigma_rel_diff_max = ctrl->nmpc.diag_sigma_rel_diff_max;
}

CCMPC_API void ccmpc_diagnose_last_state(
    const CcmpcController *ctrl,
    int risk_mode_override,
    double *cost_6,
    double *grad_raw_6,
    double *grad_scaled_6,
    double *delta_20x10_out
) {
    CcmpcCostDiag diag;
    double delta_tmp[CCMPC_HORIZON][CCMPC_K_SLOTS];
    int i, k, s;
    if (!ctrl) return;
    joint_nmpc_diagnose_components(
        &ctrl->nmpc, ctrl->goal_state, &ctrl->horizon, ctrl->perc.x_hat,
        ctrl->nmpc.U_prev, risk_mode_override, &diag, delta_tmp
    );
    for (i = 0; i < 6; ++i) {
        if (cost_6) cost_6[i] = diag.cost[i];
        if (grad_raw_6) grad_raw_6[i] = diag.grad_norm_raw[i];
        if (grad_scaled_6) grad_scaled_6[i] = diag.grad_norm_scaled[i];
    }
    if (delta_20x10_out) {
        for (k = 0; k < CCMPC_HORIZON; ++k) {
            for (s = 0; s < CCMPC_K_SLOTS; ++s) {
                delta_20x10_out[k * CCMPC_K_SLOTS + s] = delta_tmp[k][s];
            }
        }
    }
}

extern void joint_nmpc_compare_opt_vs_uni_frozen(
    const CcmpcNmpcState *st_in,
    const double goal_state[7],
    const CcmpcHorizonContext *hctx,
    const double x_hat[CCMPC_NX],
    double *delta_l2_diff,
    double *u_l2_diff,
    double *u0_l2_diff,
    double *x_max_pos_diff,
    double *x_mean_pos_diff
);

CCMPC_API void ccmpc_compare_opt_vs_uni_frozen(
    const CcmpcController *ctrl,
    double *delta_l2_diff,
    double *u_l2_diff,
    double *u0_l2_diff,
    double *x_max_pos_diff,
    double *x_mean_pos_diff
) {
    if (!ctrl) return;
    joint_nmpc_compare_opt_vs_uni_frozen(
        &ctrl->nmpc, ctrl->goal_state, &ctrl->horizon, ctrl->perc.x_hat,
        delta_l2_diff, u_l2_diff, u0_l2_diff, x_max_pos_diff, x_mean_pos_diff
    );
}

CCMPC_API void ccmpc_test_kkt_compare(
    const double *pi_arr,
    const double *dw_arr,
    const double *sw_arr,
    int n_act,
    double d_min,
    double d_max,
    double eps_cap,
    double *max_delta_diff_out,
    double *obj_gap_out,
    double *kkt_res_newton_out,
    double *kkt_res_bisect_out,
    double *primal_feas_newton_out,
    double *time_newton_us_out,
    double *time_bisect_us_out
) {
    joint_nmpc_compare_kkt_solvers(
        pi_arr, dw_arr, sw_arr, n_act, d_min, d_max, eps_cap,
        max_delta_diff_out, obj_gap_out, kkt_res_newton_out, kkt_res_bisect_out,
        primal_feas_newton_out, time_newton_us_out, time_bisect_us_out
    );
}

extern void joint_nmpc_test_narrow_gate(
    double gate_dw_center,
    double sigma_w_gate,
    double d_max,
    int risk_mode,
    int use_dist_penalty,
    double *y_end_out,
    double *y_max_out,
    double *min_dw_out,
    double *sum_delta_out,
    double *sum_risk_out,
    double *max_cell_viol_out,
    double *kkt_res_out,
    int *hard_feasible_out
);

CCMPC_API void ccmpc_test_narrow_gate(
    double gate_dw_center,
    double sigma_w_gate,
    double d_max,
    int risk_mode,
    int use_dist_penalty,
    double *y_end_out,
    double *y_max_out,
    double *min_dw_out,
    double *sum_delta_out,
    double *sum_risk_out,
    double *max_cell_viol_out,
    double *kkt_res_out,
    int *hard_feasible_out
) {
    joint_nmpc_test_narrow_gate(
        gate_dw_center, sigma_w_gate, d_max, risk_mode, use_dist_penalty,
        y_end_out, y_max_out, min_dw_out, sum_delta_out, sum_risk_out,
        max_cell_viol_out, kkt_res_out, hard_feasible_out
    );
}
