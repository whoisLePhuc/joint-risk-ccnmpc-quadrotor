#ifndef CCMPC_TYPES_H
#define CCMPC_TYPES_H

#ifdef _WIN32
  #ifdef CCMPC_BUILD_DLL
    #define CCMPC_API __declspec(dllexport)
  #elif defined(CCMPC_USE_DLL)
    #define CCMPC_API __declspec(dllimport)
  #else
    #define CCMPC_API
  #endif
#else
  #define CCMPC_API
#endif

#define CCMPC_PI            3.14159265358979323846
#define CCMPC_G             9.81
#define CCMPC_MASS          0.027
#define CCMPC_IXX           2.3951e-5
#define CCMPC_IYY           2.3951e-5
#define CCMPC_IZZ           3.2347e-5
#define CCMPC_D_LIN         0.30
#define CCMPC_D_ANG_X       4.0e-5
#define CCMPC_D_ANG_Y       4.0e-5
#define CCMPC_D_ANG_Z       1.0e-5

#define CCMPC_NX            13
#define CCMPC_NU            4
#define CCMPC_NE            12
#define CCMPC_HORIZON       20
#define CCMPC_STEPS         21
#define CCMPC_N_OBS         20
#define CCMPC_N_CLR         26

#define CCMPC_MPC_DT        0.05
#define CCMPC_PLANT_DT      0.005
#define CCMPC_DURATION_S    55.0
#define CCMPC_N_SIM_STEPS   1101

/* 5-Face Body-Fixed FLU FOV & Known-Obstacle Tracking Parameters */
#define CCMPC_DEPTH_W             48
#define CCMPC_DEPTH_H             36
#define CCMPC_DEPTH_N             (CCMPC_DEPTH_W * CCMPC_DEPTH_H)
#define CCMPC_HFOV_DEG            87.0
#define CCMPC_VFOV_DEG            58.0
#define CCMPC_RANGE_MIN           0.05
#define CCMPC_RANGE_MAX           3.0
#define CCMPC_SIGMA_RAY           0.004
#define CCMPC_PROB_DET            0.98
#define CCMPC_FLOOR_FILTER_Z      0.08
#define CCMPC_CEIL_FILTER_Z       2.68
#define CCMPC_WALL_FILTER_M       0.16

#define CCMPC_VOXEL_SIZE          0.28
#define CCMPC_MAX_VOXELS          300
#define CCMPC_VOXEL_HASH_SIZE     1024
#define CCMPC_VOXEL_UNSEEN_TTL    1.8
#define CCMPC_STATIC_KEEP_DIST    6.5
#define CCMPC_DYN_SPEED_THR       0.15
#define CCMPC_VOXEL_POS_CAP       0.16

#define CCMPC_MAX_TRACKS          48
#define CCMPC_OCBE_MIN_R          0.22
#define CCMPC_OCBE_MAX_R          0.45
#define CCMPC_OCBE_MIN_SZ         0.25
#define CCMPC_TRACK_MATCH_DIST    0.90
#define CCMPC_TRACK_MAX_MISS      3
#define CCMPC_TRACK_MIN_DYN_AGE   3
#define CCMPC_SINGER_JERK_STD     35.0
#define CCMPC_SINGER_TAU_A        0.35

#define CCMPC_K_SLOTS             10
#define CCMPC_SLOT_HYST           0.06
#define CCMPC_SAFETY_MARGIN       0.19
#define CCMPC_DRONE_R             0.06
#define CCMPC_INFLATION_M         (CCMPC_DRONE_R + CCMPC_SAFETY_MARGIN)
#define CCMPC_DIST_SMOOTH_M2      1.0e-6

/* Dual-Mode Risk Allocation & Shared CC-NMPC Constraints (Sections 3.2 & 3.3) */
/* Boole budget: 0.10 by default, changed only through ccmpc_set_option("total_eps"). */
extern double g_ccmpc_total_eps;
#define CCMPC_TOTAL_EPS               g_ccmpc_total_eps
#define CCMPC_EPS_REL                 (g_ccmpc_total_eps / 0.10)   /* scales the risk thresholds of the solver */
#define CCMPC_DELTA_MIN               1.0e-4
#define CCMPC_DELTA_MAX               0.05
#define CCMPC_RISK_MODE_OPTIMIZED     0
#define CCMPC_RISK_MODE_UNIFORM       1
#define CCMPC_RISK_MODE_IRA           2
/* Paper baseline: no allocation variable. AL on sum(p) <= eps and p_i <= d_max, needs enable_al = 1. */
#define CCMPC_RISK_MODE_SUM           3
/* Acceptance test of the safety filter (option filter_test) */
#define CCMPC_FILTER_TEST_NATIVE      0   /* uniform share in UNIFORM mode, d_max and sum otherwise (v1.0.2) */
#define CCMPC_FILTER_TEST_SUM         1   /* every mode: p_i <= d_max and sum <= eps    */
#define CCMPC_FILTER_TEST_SHARE       2   /* every mode: p_i <= eps / n                 */
#define CCMPC_UNIFORM_MAX_INNER_ITERS 30

#define CCMPC_CC_WHITENED_WEIGHT      650.0
#define CCMPC_CORE_WHITENED_WEIGHT    9000.0
#define CCMPC_CORE_ONSET_W            1.14
#define CCMPC_FOV_APEX_TOL            0.06
#define CCMPC_FOV_SLACK_WEIGHT        55.0
#define CCMPC_TILT_COS_MIN            0.68
#define CCMPC_TILT_WEIGHT             2000.0
#define CCMPC_SPEED_CAP_MPS           1.95
#define CCMPC_SPEED_CAP_WEIGHT        120.0
#define CCMPC_OPT_MARGIN              0.34
#define CCMPC_EVAL_MARGIN             0.25

#define CCMPC_U_LB_0       (-0.085)
#define CCMPC_U_UB_0        0.085
#define CCMPC_U_LB_RP      (-0.002)
#define CCMPC_U_UB_RP       0.002
#define CCMPC_U_LB_YAW     (-0.0004)
#define CCMPC_U_UB_YAW      0.0004

typedef struct {
    double px, py, pz;
    double sx, sy, sz;
    double yaw_rad;
    int is_dynamic;
} CcmpcBoxObs;

typedef struct {
    double u_cmd[CCMPC_NU];
    double u_nmpc[CCMPC_NU];
    double x_ref_next[CCMPC_NX];
    double slot_obs_hat[CCMPC_K_SLOTS][6];
    double slot_semi_axes[CCMPC_K_SLOTS][3];
    double slot_delta_crit[CCMPC_K_SLOTS];
    double slot_r_safe_crit[CCMPC_K_SLOTS];
    double slot_sigma_w_crit[CCMPC_K_SLOTS];
    int    slot_active[CCMPC_K_SLOTS];
    int    slot_track_id[CCMPC_K_SLOTS];
    double scene_seen_mask[CCMPC_N_OBS];
    int    n_voxels_confirmed;
    int    n_tracks_total;
    int    n_slots_used;
    double depth_min_m;
    double depth_max_m;
    double budget_used;
    double sum_actual_risk;
    double fov_max_viol_m;
    double s_norm_smc;
    double solve_time_ms;
    int    is_safe;
} CcmpcStepOutput;

#endif /* CCMPC_TYPES_H */
