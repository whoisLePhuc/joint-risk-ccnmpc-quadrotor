#ifndef JOINT_NMPC_H
#define JOINT_NMPC_H

#include "ccmpc_types.h"
#include "horizon_cov.h"

typedef struct {
    double s_prog;
    double U_prev[CCMPC_HORIZON][CCMPC_NU];
    double X_prev[CCMPC_STEPS][CCMPC_NX];
    int    has_u_prev;
    double delta_prev[CCMPC_HORIZON][CCMPC_K_SLOTS];
    int    has_delta_prev;
    int    prev_slot_ids[CCMPC_K_SLOTS];
    double prev_target_yaw;
    int    has_target_yaw;
    double prev_lane_x;
    int    has_lane_x;
    int    z_mode;
    int    risk_mode;
    double delta_max_override;
    double last_kkt_nu;
    double last_kkt_residual;
    /* Architectural ablation controls (defaults: all enabled, core_weight_override < 0 -> 9000.0) */
    int    enable_apf;
    int    enable_homotopy;
    int    enable_fov;
    int    enable_prob_penalty;
    int    enable_dist_penalty;
    double core_weight_override;
    /* Hard-Feasibility Augmented Lagrangian & Post-SMC Gate controls */
    int    enable_al;
    int    enable_feas_gate;
    int    psf_horizon_steps; /* 0: legacy gate, >0: Predictive Safety Filter short horizon (e.g. 3, 5, 10) */
    double al_lambda[CCMPC_HORIZON][CCMPC_K_SLOTS];
    double al_rho;
    int    has_al_lambda;
    /* Per-step hard-feasibility diagnostics */
    double last_max_indiv_cc_res;
    double last_agg_risk_viol;
    double last_budget_viol;
    int    last_fallback_active;
    /* Detailed stage-by-stage gate diagnostics */
    double diag_pre_gate_cv;
    double diag_post_smc_cv;
    double diag_post_fb_cv;
    double diag_final_cv;
    double diag_pre_gate_sump;
    double diag_post_smc_sump;
    double diag_final_sump;
    int    diag_gate_action; /* 0:pass_smc, 1:reject_smc, 2:fb_feas, 3:fb_infeas */
    /* Phase-1 per-step & direct-allocation diagnostics */
    double diag_step_viol_smc[CCMPC_HORIZON];
    double diag_step_viol_nmpc[CCMPC_HORIZON];
    int    diag_direct_feas_smc;
    int    diag_direct_feas_nmpc;
    int    diag_direct_feas_smc_tn;
    int    diag_direct_feas_nmpc_tn;
    double diag_sigma_rel_diff_max;
    /* Paper experiments */
    int    filter_test;       /* CCMPC_FILTER_TEST_*: which acceptance test the safety filter uses */
    double guide_p[3];        /* last subgoal of the guidance planner (diagnostic)                 */
    int guide_switch;         /* 1: take another side when a hold ended without progress           */
    double hold_y0;           /* position along the corridor when the hold began                   */
    int hold_used;            /* 1 once a hold has been started                                    */
    double guide_hold_s;      /* blocked view: keep the chosen side for this long (0 = off)       */
    double hold_x;            /* side that is held                                                */
    int hold_left;            /* remaining steps of the hold                                      */
    double guide_keep;        /* blocked view: weight in (0,1) on the cost of the passage chosen before (0 = off) */
    int guide_off;            /* 1: no guidance planner, the target is the goal                    */
    double keep_x;            /* passage chosen before                                             */
    int has_keep_x;
    double lane_scale;        /* scale of the lane memory of the guidance (0 = 1.0)                */
    double rho_scale;         /* scale of the AL penalty (0 = 1.0)                                 */
    double al_lambda_sum;     /* multiplier of sum(p) <= eps in SUM mode                           */
    double plan_sum_p;        /* returned plan, before SMC and filter, true-normal sigma           */
    double plan_max_p;
    int    plan_n_act;
    int    plan_ok_sum;       /* plan passes the CCMPC_FILTER_TEST_SUM test                        */
    int    plan_ok_share;     /* plan passes the CCMPC_FILTER_TEST_SHARE test                      */
    unsigned char track_dyn[CCMPC_MAX_TRACKS];
} CcmpcNmpcState;

typedef struct {
    /* 0:tracking, 1:core, 2:prob, 3:dist, 4:fov, 5:control */
    double cost[6];
    double grad_norm_raw[6];
    double grad_norm_scaled[6];
    double total_cost;
    double total_grad_norm_raw;
    double total_grad_norm_scaled;
} CcmpcCostDiag;

void joint_nmpc_init(CcmpcNmpcState *st);

void joint_nmpc_diagnose_components(
    const CcmpcNmpcState *st,
    const double goal_state[7],
    const CcmpcHorizonContext *hctx,
    const double x_hat[CCMPC_NX],
    const double U_in[CCMPC_HORIZON][CCMPC_NU],
    int risk_mode,
    CcmpcCostDiag *diag_out,
    double delta_out[CCMPC_HORIZON][CCMPC_K_SLOTS]
);

void joint_nmpc_compare_kkt_solvers(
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

void joint_nmpc_build_seed_states(
    const CcmpcNmpcState *st,
    const double x_hat[CCMPC_NX],
    const double goal_state[7],
    double seed_states[CCMPC_STEPS][CCMPC_NX]
);

void joint_nmpc_step(
    CcmpcNmpcState *st,
    const double goal_state[7],
    const CcmpcHorizonContext *hctx,
    const double x_hat[CCMPC_NX],
    double u_nmpc[CCMPC_NU],
    double x_ref_next[CCMPC_NX],
    double delta_crit_out[CCMPC_K_SLOTS],
    double r_safe_crit_out[CCMPC_K_SLOTS],
    double sigma_w_crit_out[CCMPC_K_SLOTS],
    double *budget_used,
    double *sum_actual_risk_out,
    double *fov_max_viol_out,
    int *is_safe,
    double *solve_time_ms
);

#endif /* JOINT_NMPC_H */
