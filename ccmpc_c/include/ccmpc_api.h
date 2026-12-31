#ifndef CCMPC_API_H
#define CCMPC_API_H

#include "ccmpc_types.h"
#include "fov_depth_kf.h"
#include "horizon_cov.h"
#include "joint_nmpc.h"
#include "smc_tracker.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct CcmpcController {
    CcmpcPerceptionState perc;
    CcmpcHorizonContext horizon;
    CcmpcNmpcState nmpc;
    CcmpcSmcState smc;
    double u_prev[CCMPC_NU];
    double goal_state[7];
    double x_start[CCMPC_NX];
    int step_count;
    int smc_enabled;
    int oracle_pred_enabled;
} CcmpcController;

CCMPC_API double ccmpc_now_ms(void);
CCMPC_API CcmpcController* ccmpc_create(void);
CCMPC_API void ccmpc_destroy(CcmpcController *ctrl);
CCMPC_API void ccmpc_set_risk_mode(CcmpcController *ctrl, int risk_mode);
CCMPC_API int  ccmpc_get_risk_mode(const CcmpcController *ctrl);
CCMPC_API void ccmpc_set_smc_enabled(CcmpcController *ctrl, int enabled);
CCMPC_API int  ccmpc_get_smc_enabled(const CcmpcController *ctrl);
CCMPC_API void ccmpc_reset(CcmpcController *ctrl,
                           const double *x0_13,
                           const double *obs0_20x3);
CCMPC_API void ccmpc_step(CcmpcController *ctrl,
                          const double *x_true_13,
                          const double *obs_pos_true_20x3,
                          CcmpcStepOutput *out);
CCMPC_API void ccmpc_get_obs_pos(double t, double *obs_pos_20x3);
CCMPC_API void ccmpc_get_obs_specs(double *obs_sz_20x3, double *obs_yaw_rad_20);
CCMPC_API void ccmpc_get_clearance(const double *pos_3, double t,
                                   double *c_vec_26, double *min_clr_out);
CCMPC_API void ccmpc_get_goal(double *goal_state_7);
CCMPC_API void ccmpc_set_scenario(int scenario_id);
CCMPC_API int  ccmpc_get_scenario(void);
CCMPC_API void ccmpc_set_obs_motion_profile(int profile_id);
/* Named run-time options for the paper experiments (list in ccmpc_api.c). Return 1 on success, 0 if unknown/invalid. */
CCMPC_API int  ccmpc_set_option(CcmpcController *ctrl, const char *name, double value);
CCMPC_API int  ccmpc_get_option(const CcmpcController *ctrl, const char *name, double *value);
/* Scenario 2: 20 rows of (size xyz, yaw_rad, is_dynamic, center xyz, amplitude xyz, freq_hz, phase_rad). */
CCMPC_API void ccmpc_set_custom_map(const double *map20x13);
CCMPC_API void ccmpc_get_obs_present(int *present_20, int *is_dynamic_20);
CCMPC_API void ccmpc_get_corridor(double *bounds_6);
CCMPC_API void ccmpc_set_delta_max(CcmpcController *ctrl, double delta_max);
CCMPC_API double ccmpc_get_delta_max(const CcmpcController *ctrl);
CCMPC_API double ccmpc_get_kkt_residual(const CcmpcController *ctrl);
CCMPC_API void ccmpc_set_ablation(
    CcmpcController *ctrl,
    int enable_apf,
    int enable_homotopy,
    int enable_fov,
    int enable_prob_penalty,
    int enable_dist_penalty,
    double core_weight_override
);
CCMPC_API void ccmpc_set_al_feas(
    CcmpcController *ctrl,
    int enable_al,
    int enable_feas_gate
);
CCMPC_API void ccmpc_set_psf_horizon(CcmpcController *ctrl, int psf_horizon_steps);
CCMPC_API void ccmpc_get_feas_diag(
    const CcmpcController *ctrl,
    double *max_indiv_cc_res,
    double *agg_risk_viol,
    double *budget_viol,
    double *kkt_res,
    int *fallback_active
);
CCMPC_API void ccmpc_set_oracle_pred(CcmpcController *ctrl, int enabled);
CCMPC_API void ccmpc_set_pred_model(CcmpcController *ctrl, int model_id);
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
);
CCMPC_API void ccmpc_get_phase1_diag(
    const CcmpcController *ctrl,
    double *step_viol_smc_20,
    double *step_viol_nmpc_20,
    int *direct_feas_smc,
    int *direct_feas_nmpc,
    int *direct_feas_smc_tn,
    int *direct_feas_nmpc_tn,
    double *sigma_rel_diff_max
);
CCMPC_API void ccmpc_diagnose_last_state(
    const CcmpcController *ctrl,
    int risk_mode_override,
    double *cost_6,
    double *grad_raw_6,
    double *grad_scaled_6,
    double *delta_20x10_out
);
CCMPC_API void ccmpc_compare_opt_vs_uni_frozen(
    const CcmpcController *ctrl,
    double *delta_l2_diff,
    double *u_l2_diff,
    double *u0_l2_diff,
    double *x_max_pos_diff,
    double *x_mean_pos_diff
);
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
);

#ifdef __cplusplus
}
#endif

#endif /* CCMPC_API_H */
