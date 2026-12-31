#include "joint_nmpc.h"
#include "env_corridor.h"
#include "quad_dynamics.h"
#include "ccmpc_api.h"
#include <math.h>
#include <string.h>

#define DP_LAYERS 10
#define DP_LANES  15

double g_ccmpc_total_eps = 0.10;

typedef struct {
    int enable_apf;
    int enable_homotopy;
    int enable_fov;
    int enable_prob;
    int enable_dist;
    int enable_al;
    double core_weight;
    double al_rho;
    double al_lambda[CCMPC_HORIZON][CCMPC_K_SLOTS];
    double sum_rho;      /* SUM mode: penalty and multiplier of the single constraint sum(p) <= eps */
    double sum_lambda;
} CcmpcAblCfg;

static CcmpcAblCfg g_abl = {1, 1, 1, 1, 1, 0, CCMPC_CORE_WHITENED_WEIGHT, 4.0e5, {{0.0}}, 0.0, 0.0};

static void sync_ablation_from_state(const CcmpcNmpcState *st) {
    if (!st) {
        g_abl.enable_apf = 1;
        g_abl.enable_homotopy = 1;
        g_abl.enable_fov = 1;
        g_abl.enable_prob = 1;
        g_abl.enable_dist = 1;
        g_abl.enable_al = 0;
        g_abl.core_weight = CCMPC_CORE_WHITENED_WEIGHT;
        g_abl.al_rho = 4.0e5;
        memset(g_abl.al_lambda, 0, sizeof(g_abl.al_lambda));
        return;
    }
    g_abl.enable_apf = st->enable_apf ? 1 : 0;
    g_abl.enable_homotopy = st->enable_homotopy ? 1 : 0;
    g_abl.enable_fov = st->enable_fov ? 1 : 0;
    g_abl.enable_prob = st->enable_prob_penalty ? 1 : 0;
    g_abl.enable_dist = st->enable_dist_penalty ? 1 : 0;
    g_abl.enable_al = st->enable_al ? 1 : 0;
    g_abl.core_weight = (st->core_weight_override >= 0.0)
        ? st->core_weight_override
        : CCMPC_CORE_WHITENED_WEIGHT;
    g_abl.al_rho = (st->al_rho > 1.0) ? st->al_rho : 4.0e5;
    memcpy(g_abl.al_lambda, st->al_lambda, sizeof(g_abl.al_lambda));
}

/* Signed surface separation from sphere of radius r_drone_margin to yaw-rotated ellipsoid */
static double ellip_surface_clearance(
    const double p[3],
    const double center[3],
    const double semi_axes[3],
    double yaw_rad,
    double r_drone_margin
) {
    double dx = p[0] - center[0];
    double dy = p[1] - center[1];
    double dz = p[2] - center[2];
    double cy = cos(yaw_rad);
    double sy = sin(yaw_rad);
    double lx =  cy * dx + sy * dy;
    double ly = -sy * dx + cy * dy;
    double lz = dz;
    double a0 = (semi_axes[0] > 1.0e-3) ? semi_axes[0] : 1.0e-3;
    double a1 = (semi_axes[1] > 1.0e-3) ? semi_axes[1] : 1.0e-3;
    double a2 = (semi_axes[2] > 1.0e-3) ? semi_axes[2] : 1.0e-3;
    double nx = lx / a0;
    double ny = ly / a1;
    double nz = lz / a2;
    double en = sqrt(nx*nx + ny*ny + nz*nz);
    double dist = sqrt(dx*dx + dy*dy + dz*dz);
    if (dist < 1.0e-12) {
        double m_ax = a0;
        if (a1 < m_ax) m_ax = a1;
        if (a2 < m_ax) m_ax = a2;
        return -m_ax - r_drone_margin;
    }
    if (en < 1.0e-12) {
        return -dist - r_drone_margin;
    }
    return dist - (dist / en) - r_drone_margin;
}

/* Signed surface clearance + outward unit normal for APF guidance */
static double ellip_surface_dist_and_normal(
    const double p[3],
    const double center[3],
    const double semi_axes[3],
    double yaw_rad,
    double r_drone_margin,
    double n_out[3]
) {
    double d_surf = ellip_surface_clearance(p, center, semi_axes, yaw_rad, r_drone_margin);
    double dx = p[0] - center[0];
    double dy = p[1] - center[1];
    double dz = p[2] - center[2];
    double cy = cos(yaw_rad);
    double sy = sin(yaw_rad);
    double lx =  cy * dx + sy * dy;
    double ly = -sy * dx + cy * dy;
    double lz = dz;
    double a0 = (semi_axes[0] > 1.0e-3) ? semi_axes[0] : 1.0e-3;
    double a1 = (semi_axes[1] > 1.0e-3) ? semi_axes[1] : 1.0e-3;
    double a2 = (semi_axes[2] > 1.0e-3) ? semi_axes[2] : 1.0e-3;
    double gxl = lx / (a0 * a0);
    double gyl = ly / (a1 * a1);
    double gzl = lz / (a2 * a2);
    double gx = cy * gxl - sy * gyl;
    double gy = sy * gxl + cy * gyl;
    double gz = gzl;
    double gn = sqrt(gx*gx + gy*gy + gz*gz);
    if (gn > 1.0e-9) {
        n_out[0] = gx / gn; n_out[1] = gy / gn; n_out[2] = gz / gn;
    } else {
        n_out[0] = 0.0; n_out[1] = -1.0; n_out[2] = 0.0;
    }
    return d_surf;
}

static void compute_whitened_dist(
    const double p[3],
    const double obs[3],
    const double S[9],
    double y_out[3],
    double *dw_out
) {
    double dx0 = p[0] - obs[0];
    double dx1 = p[1] - obs[1];
    double dx2 = p[2] - obs[2];
    double y0 = S[0]*dx0 + S[1]*dx1 + S[2]*dx2;
    double y1 = S[3]*dx0 + S[4]*dx1 + S[5]*dx2;
    double y2 = S[6]*dx0 + S[7]*dx1 + S[8]*dx2;
    y_out[0] = y0; y_out[1] = y1; y_out[2] = y2;
    *dw_out = sqrt(y0*y0 + y1*y1 + y2*y2 + CCMPC_DIST_SMOOTH_M2);
}

static double probe_free_slots(
    const double pp[3],
    const CcmpcHorizonContext *hctx,
    int k_idx,
    int self_s
) {
    double b[6], fs, d1, d2, d3;
    int s;
    env_get_corridor_bounds(b);
    fs = pp[0] - b[0];
    d1 = b[1] - pp[0];
    d2 = pp[2] - b[4];
    d3 = b[5] - pp[2];
    if (d1 < fs) fs = d1;
    if (d2 < fs) fs = d2;
    if (d3 < fs) fs = d3;

    for (s = 0; s < CCMPC_K_SLOTS; ++s) {
        double ds;
        if (s == self_s || !hctx->slot_active[s]) continue;
        ds = ellip_surface_clearance(pp, hctx->slot_pred[s][k_idx], hctx->slot_semi_axes[s],
                                     hctx->slot_yaw_rad[s], CCMPC_INFLATION_M);
        if (ds < fs) fs = ds;
    }
    return fs;
}

static double dp_point_clearance(
    double px,
    double py,
    double pz,
    int k_idx,
    const CcmpcHorizonContext *hctx,
    const double b[6]
) {
    double p[3];
    double clr, wr;
    int s;

    p[0] = px; p[1] = py; p[2] = pz;
    clr = px - b[0];
    wr = b[1] - px;
    if (wr < clr) clr = wr;
    if (k_idx < 1) k_idx = 1;
    if (k_idx > CCMPC_HORIZON) k_idx = CCMPC_HORIZON;

    for (s = 0; s < CCMPC_K_SLOTS; ++s) {
        int k_fwd = (k_idx + 6 <= CCMPC_HORIZON) ? (k_idx + 6) : CCMPC_HORIZON;
        const double *po0, *po, *po_f;
        double dj, yaw_s, vspd;
        if (!hctx->slot_active[s]) continue;
        po0 = hctx->slot_pred[s][0];
        po = hctx->slot_pred[s][k_idx];
        po_f = hctx->slot_pred[s][k_fwd];
        yaw_s = hctx->slot_yaw_rad[s];
        vspd = ccmpc_norm3(hctx->slot_vel[s]);
        if (fabs(py - po[1]) > 2.4 && fabs(py - po0[1]) > 2.4) continue;
        {
            double dp_r = (fabs(hctx->slot_vel[s][0]) > 0.35) ? 0.18 : 0.06;
            dj = ellip_surface_clearance(p, po, hctx->slot_semi_axes[s], yaw_s, dp_r);
            if (dj < clr) clr = dj;
            if (k_idx <= 12 || vspd < 0.70) {
                double dj0 = ellip_surface_clearance(p, po0, hctx->slot_semi_axes[s], yaw_s, dp_r);
                if (dj0 < clr) clr = dj0;
            }
            if (k_fwd > k_idx && (fabs(po_f[0] - po[0]) > 0.08 || fabs(po_f[2] - po[2]) > 0.08)) {
                double dj_f = ellip_surface_clearance(p, po_f, hctx->slot_semi_axes[s], yaw_s, dp_r);
                if (dj_f < clr) clr = dj_f;
            }
            /* Guard against sinusoidal turnaround for vertically oscillating obstacles */
            if (fabs(hctx->slot_vel[s][2]) > 0.15 || (hctx->slot_semi_axes[s][2] < 0.56 && vspd > 0.02)) {
                double p_mid[3];
                double dj_m;
                p_mid[0] = po0[0]; p_mid[1] = po0[1]; p_mid[2] = 1.35;
                dj_m = ellip_surface_clearance(p, p_mid, hctx->slot_semi_axes[s], yaw_s, 0.06);
                if (dj_m < clr) clr = dj_m;
            }
        }
    }
    return clr;
}

static double dp_segment_min_clearance(
    double x0, double y0, double z0,
    double x1, double y1, double z1,
    int k0, int k1,
    double s_start,
    const CcmpcHorizonContext *hctx,
    const double b[6]
) {
    double dx = x1 - x0;
    double dy = y1 - y0;
    double seg_len = sqrt(dx * dx + dy * dy);
    int n_samp = 1 + (int)(seg_len / 0.22);
    double min_c = 1.0e9;
    int s;

    if (n_samp < 1) n_samp = 1;
    if (n_samp > 12) n_samp = 12;

    for (s = 1; s <= n_samp; ++s) {
        double frac = s_start + (1.0 - s_start) * ((double)s / (double)n_samp);
        double px = x0 + frac * (x1 - x0);
        double py = y0 + frac * (y1 - y0);
        double pz = z0 + frac * (z1 - z0);
        int k_idx = k0 + (int)((double)(k1 - k0) * frac + 0.5);
        double c;
        if (k_idx < 1) k_idx = 1;
        if (k_idx > CCMPC_HORIZON) k_idx = CCMPC_HORIZON;
        c = dp_point_clearance(px, py, pz, k_idx, hctx, b);
        if (c < min_c) min_c = c;
    }
    return min_c;
}

static void compute_corridor_dp_subgoal(
    CcmpcNmpcState *st,
    const double x_hat[CCMPC_NX],
    const double p_start[3],
    const double pg_full[3],
    const CcmpcHorizonContext *hctx,
    const double b[6],
    double pg_out[3]
) {
    double r_req = CCMPC_INFLATION_M + 0.25;
    double r_pref = 0.88;
    double y_span, rem_y, clr_now, los_thresh;
    double dp_span, dp_dy, max_los_d;
    double z_band, short_y_end, z_los_start;
    double x_min_g, x_max_g;
    double x_grid[DP_LANES], y_grid[DP_LAYERS], z_grid[DP_LAYERS];
    int k_grid[DP_LAYERS];
    double nc[DP_LAYERS][DP_LANES];
    double dp[DP_LAYERS][DP_LANES];
    int par[DP_LAYERS][DP_LANES];
    double x_path[DP_LAYERS];
    double ec[DP_LAYERS][DP_LANES][9];
    int best_m, cur_m, chosen_l, has_short_ahead;
    int s, l, m, mp;

    dp_span = (CCMPC_RANGE_MAX > 1.2) ? (CCMPC_RANGE_MAX - 0.15) : 1.05;
    dp_dy = dp_span / (double)(DP_LAYERS - 2);
    max_los_d = 0.80 * CCMPC_RANGE_MAX;

    y_span = pg_full[1] - p_start[1];
    if (y_span < 1.0e-6) y_span = 1.0e-6;
    rem_y = pg_full[1] - x_hat[1];
    clr_now = dp_point_clearance(x_hat[0], x_hat[1], x_hat[2], 1, hctx, b);
    los_thresh = (clr_now - 0.02 < 0.48) ? ccmpc_clamp(clr_now - 0.02, 0.30, 0.48) : 0.48;

    /* Online 3D over/under check for low/high horizontal bars using ONLY OCBE estimates */
    has_short_ahead = 0;
    short_y_end = -1.0e9;
    z_band = p_start[2] + (pg_full[2] - p_start[2]) * ccmpc_clamp((x_hat[1] - p_start[1]) / y_span, 0.0, 1.0);
    for (s = 0; s < CCMPC_K_SLOTS; ++s) {
        const double *po0, *po_mid;
        double dy_obs, vfov_half;
        int fits_in_vfov, keep_latched;
        if (!hctx->slot_active[s]) continue;
        po0 = hctx->slot_pred[s][1];
        po_mid = hctx->slot_pred[s][12];
        dy_obs = po0[1] - x_hat[1];
        vfov_half = tan(0.5 * CCMPC_VFOV_DEG * (CCMPC_PI / 180.0)) * ((dy_obs > 0.4) ? dy_obs : 0.4);
        fits_in_vfov = ((dy_obs >= 1.15) &&
            (fabs(po0[2] - x_hat[2]) + hctx->slot_semi_axes[s][2] < 0.90 * vfov_half))
            || (fabs(hctx->slot_vel[s][2]) > 0.35);
        keep_latched = (st->z_mode != 0) && (dy_obs >= -0.45) && (dy_obs < 1.25);
        if (hctx->slot_semi_axes[s][2] < 0.56 && (fits_in_vfov || keep_latched) &&
            dy_obs >= -0.45 && dy_obs <= (CCMPC_RANGE_MAX - 0.20) &&
            fabs(po0[0] - x_hat[0]) < hctx->slot_semi_axes[s][0] + 0.65) {
            double z_mid_corr = 0.5 * (b[4] + b[5]);
            has_short_ahead = 1;
            short_y_end = po0[1] + 0.55;
            if (st->z_mode == 0) {
                st->z_mode = (po_mid[2] <= z_mid_corr) ? 1 : -1;
            } else if (dy_obs > 1.25) {
                double z_cur = (st->z_mode > 0) ? (b[5] - 0.65) : (b[4] + 0.65);
                if (fabs(z_cur - po_mid[2]) < 0.50) {
                    st->z_mode = (po_mid[2] <= z_mid_corr) ? 1 : -1;
                }
            }
            z_band = (st->z_mode > 0) ? (b[5] - 0.65) : (b[4] + 0.65);
            break;
        }
    }
    if (!has_short_ahead) {
        st->z_mode = 0;
    }

    if (rem_y <= max_los_d) {
        double c_goal = dp_segment_min_clearance(
            x_hat[0], x_hat[1], x_hat[2],
            pg_full[0], pg_full[1], pg_full[2],
            1, CCMPC_HORIZON, 0.15, hctx, b
        );
        if (c_goal >= los_thresh) {
            pg_out[0] = pg_full[0];
            pg_out[1] = pg_full[1];
            pg_out[2] = pg_full[2];
            st->prev_lane_x = pg_full[0];
            st->has_lane_x = 1;
            return;
        }
    }

    x_min_g = b[0] + 0.56;
    x_max_g = b[1] - 0.56;
    for (m = 0; m < DP_LANES; ++m) {
        x_grid[m] = x_min_g + (x_max_g - x_min_g) * ((double)m / (double)(DP_LANES - 1));
    }

    y_grid[0] = x_hat[1];
    y_grid[1] = (x_hat[1] < pg_full[1]) ? x_hat[1] : pg_full[1];
    for (l = 2; l < DP_LAYERS; ++l) {
        double yv = x_hat[1] + (double)(l - 1) * dp_dy;
        if (yv > pg_full[1]) yv = pg_full[1];
        y_grid[l] = yv;
    }

    for (l = 1; l < DP_LAYERS; ++l) {
        double fy = ccmpc_clamp((y_grid[l] - p_start[1]) / y_span, 0.0, 1.0);
        double z_nom_l = p_start[2] + (pg_full[2] - p_start[2]) * fy;
        int kk = (int)((y_grid[l] - x_hat[1]) / (1.20 * CCMPC_MPC_DT) + 0.5);
        z_grid[l] = (has_short_ahead && y_grid[l] <= short_y_end) ? z_band : z_nom_l;
        if (kk < 1) kk = 1;
        if (kk > CCMPC_HORIZON) kk = CCMPC_HORIZON;
        k_grid[l] = kk;
    }

    for (l = 1; l < DP_LAYERS; ++l) {
        for (m = 0; m < DP_LANES; ++m) {
            double c = dp_point_clearance(x_grid[m], y_grid[l], z_grid[l], k_grid[l], hctx, b);
            double cost = 0.0;
            double dx_c = x_grid[m] - pg_full[0];
            if (c < r_req) {
                double d = r_req - c;
                cost = 500.0 + 2000.0 * d * d;
            } else if (c < r_pref) {
                double d = r_pref - c;
                cost = 20.0 * d * d;
            }
            cost += 0.12 * dx_c * dx_c;
            if (l == DP_LAYERS - 1 && rem_y <= dp_span + 0.1) {
                cost += 6.0 * dx_c * dx_c;
            }
            if (l == 5 && st->has_lane_x) {
                double dx_h = x_grid[m] - st->prev_lane_x;
                cost += 5.5 * ((st->lane_scale > 0.0) ? st->lane_scale : 1.0) * dx_h * dx_h;
            }
            nc[l][m] = cost;
        }
    }

    for (m = 0; m < DP_LANES; ++m) {
        double dx = x_grid[m] - x_hat[0];
        double c_seg;
        double epen;
        if (fabs(dx) > 0.15) {
            c_seg = dp_segment_min_clearance(
                x_hat[0], x_hat[1], z_grid[1],
                x_grid[m], y_grid[1], z_grid[1],
                1, 1, 0.15, hctx, b
            );
        } else {
            c_seg = dp_point_clearance(x_grid[m], y_grid[1], z_grid[1], 1, hctx, b);
        }
        epen = 0.7 * dx * dx;
        if (c_seg < r_req) {
            double d = r_req - c_seg;
            epen += 500.0 + 2000.0 * d * d;
        }
        dp[1][m] = epen + nc[1][m];
        par[1][m] = m;
    }

    for (l = 2; l < DP_LAYERS; ++l) {
        for (m = 0; m < DP_LANES; ++m) {
            int mp_lo = (m - 4 > 0) ? (m - 4) : 0;
            int mp_hi = (m + 4 < DP_LANES - 1) ? (m + 4) : (DP_LANES - 1);
            dp[l][m] = 1.0e18;
            par[l][m] = m;
            for (mp = mp_lo; mp <= mp_hi; ++mp) {
                double dx = x_grid[m] - x_grid[mp];
                double c_seg = dp_segment_min_clearance(
                    x_grid[mp], y_grid[l - 1], z_grid[l - 1],
                    x_grid[m], y_grid[l], z_grid[l],
                    k_grid[l - 1], k_grid[l], 0.0, hctx, b
                );
                double epen = 0.7 * dx * dx;
                double cand;
                if (c_seg < r_req) {
                    double d = r_req - c_seg;
                    epen += 500.0 + 2000.0 * d * d;
                } else if (c_seg < r_pref) {
                    double d = r_pref - c_seg;
                    epen += 4.0 * d * d;
                }
                ec[l][m][mp - m + 4] = epen;
                cand = dp[l - 1][mp] + epen + nc[l][m];
                if (cand < dp[l][m]) {
                    dp[l][m] = cand;
                    par[l][m] = mp;
                }
            }
        }
    }

    best_m = 0;
    for (m = 1; m < DP_LANES; ++m) {
        if (dp[DP_LAYERS - 1][m] < dp[DP_LAYERS - 1][best_m]) best_m = m;
    }
    cur_m = best_m;
    for (l = DP_LAYERS - 1; l >= 1; --l) {
        x_path[l] = x_grid[cur_m];
        cur_m = par[l][cur_m];
    }

    if (st->hold_left > 0) --st->hold_left;
    chosen_l = 1;
    z_los_start = (has_short_ahead && fabs(x_hat[2] - z_band) > 0.35) ? z_band : x_hat[2];
    for (l = DP_LAYERS - 2; l >= 1; --l) {
        double dxl = x_path[l] - x_hat[0];
        double dyl = y_grid[l] - x_hat[1];
        double dist2 = sqrt(dxl * dxl + dyl * dyl);
        double c_los;
        if (l > 1 && dist2 > max_los_d) continue;
        c_los = dp_segment_min_clearance(
            x_hat[0], x_hat[1], z_los_start,
            x_path[l], y_grid[l], z_grid[l],
            1, k_grid[l], 0.15, hctx, b
        );
        if (c_los >= los_thresh) {
            chosen_l = l;
            break;
        }
    }
    if (chosen_l == 1) {
        double x_tgt = x_path[4];
        double y_esc = (x_hat[1] + 0.25 < pg_full[1]) ? (x_hat[1] + 0.25) : pg_full[1];
        if (fabs(x_tgt - x_hat[0]) < 0.35) x_tgt = x_path[5];
        if (st->guide_keep > 0.0 && st->has_keep_x) {
            /* cost of the best path through every lane of layer 4: cost to come + cost to go */
            double go[DP_LANES], nx[DP_LANES], j_old = 1.0e18, j_new = 1.0e18, x_old = x_tgt, x_new = x_tgt;
            for (m = 0; m < DP_LANES; ++m) go[m] = 0.0;
            for (l = DP_LAYERS - 1; l > 4; --l) {
                for (mp = 0; mp < DP_LANES; ++mp) nx[mp] = 1.0e18;
                for (m = 0; m < DP_LANES; ++m) {
                    for (mp = (m > 4) ? m - 4 : 0; mp <= m + 4 && mp < DP_LANES; ++mp) {
                        double cand = go[m] + nc[l][m] + ec[l][m][mp - m + 4];
                        if (cand < nx[mp]) nx[mp] = cand;
                    }
                }
                for (m = 0; m < DP_LANES; ++m) go[m] = nx[m];
            }
            for (m = 0; m < DP_LANES; ++m) {
                double j = dp[4][m] + go[m];
                if (fabs(x_grid[m] - st->keep_x) < 0.8) {
                    if (j < j_old) { j_old = j; x_old = x_grid[m]; }
                } else if (j < j_new) { j_new = j; x_new = x_grid[m]; }
            }
            x_tgt = (st->guide_keep * j_old <= j_new) ? x_old : x_new;
        }
        st->keep_x = x_tgt;
        st->has_keep_x = 1;
        if (st->guide_hold_s > 0.0) {
            if (st->hold_left > 0) {
                x_tgt = st->hold_x;
            } else {
                if (st->guide_switch && st->hold_used && x_hat[1] - st->hold_y0 < 0.5 && fabs(x_tgt - st->hold_x) < 0.8) {
                    /* the last hold made no progress: best lane at least 0.8 m away from it */
                    double best = 1.0e18;
                    for (m = 0; m < DP_LANES; ++m) {
                        if (fabs(x_grid[m] - st->hold_x) >= 0.8 && dp[4][m] < best) {
                            best = dp[4][m];
                            x_tgt = x_grid[m];
                        }
                    }
                }
                st->hold_x = x_tgt;
                st->hold_y0 = x_hat[1];
                st->hold_used = 1;
                st->hold_left = (int)(st->guide_hold_s / CCMPC_MPC_DT + 0.5);
            }
        }
        pg_out[0] = ccmpc_clamp(x_tgt, x_min_g, x_max_g);
        pg_out[1] = y_esc;
        pg_out[2] = z_grid[1];
    } else {
        pg_out[0] = x_path[chosen_l];
        pg_out[1] = y_grid[chosen_l];
        pg_out[2] = z_grid[chosen_l];
        st->keep_x = x_path[4];
        st->has_keep_x = 1;
    }
    st->prev_lane_x = x_path[5];
    st->has_lane_x = 1;
}

/* Smooth lookahead d_look yaw steering (Eq. 24) with corridor cone guard */
static double compute_d_look_yaw_ref(
    double px, double py,
    double vx, double vy,
    const double pg[3],
    const double g_full[3],
    double yaw_goal
) {
    double dx_f = g_full[0] - px;
    double dy_f = g_full[1] - py;
    double dist_f = sqrt(dx_f * dx_f + dy_f * dy_f);

    if (dist_f <= 0.45) return yaw_goal;

    {
        double dx_p = pg[0] - px;
        double dy_p = pg[1] - py;
        double dist_p = sqrt(dx_p * dx_p + dy_p * dy_p);
        double ug[2], uv[2], vnorm, v_prog, w_vel, dlx, dly, yr;
        if (dist_p > 0.35) {
            if (dy_p < 0.20) dy_p = 0.20;
            ug[0] = dx_p / sqrt(dx_p*dx_p + dy_p*dy_p);
            ug[1] = dy_p / sqrt(dx_p*dx_p + dy_p*dy_p);
        } else {
            if (dy_f < 0.20) dy_f = 0.20;
            ug[0] = dx_f / sqrt(dx_f*dx_f + dy_f*dy_f);
            ug[1] = dy_f / sqrt(dx_f*dx_f + dy_f*dy_f);
        }
        vnorm = sqrt(vx * vx + vy * vy);
        v_prog = vx * ug[0] + vy * ug[1];
        if (v_prog < 0.0) v_prog = 0.0;
        w_vel = 0.40 * ccmpc_clamp(v_prog / 0.60, 0.0, 1.0);
        if (vnorm > 1.0e-4 && w_vel > 0.0) {
            uv[0] = vx / vnorm;
            uv[1] = vy / vnorm;
            dlx = (1.0 - w_vel) * ug[0] + w_vel * uv[0];
            dly = (1.0 - w_vel) * ug[1] + w_vel * uv[1];
            if (dly < 0.20) dly = 0.20;
            yr = atan2(dly, dlx);
        } else {
            yr = atan2(ug[1], ug[0]);
        }
        if (dist_f < 0.85) {
            double blend = ccmpc_clamp((dist_f - 0.30) / 0.55, 0.0, 1.0);
            double diff = atan2(sin(yr - yaw_goal), cos(yr - yaw_goal));
            yr = yaw_goal + blend * diff;
        }
        return ccmpc_clamp(yr, 0.22 * CCMPC_PI, 0.78 * CCMPC_PI);
    }
}

static void build_t0_pd_controls(
    const double x_hat[CCMPC_NX],
    const double goal_state[7],
    double U_out[CCMPC_HORIZON][CCMPC_NU],
    double X_out[CCMPC_STEPS][CCMPC_NX]
) {
    double xc[CCMPC_NX];
    double qg[4], yaw_g;
    int k, i;
    qg[0] = goal_state[3]; qg[1] = goal_state[4]; qg[2] = goal_state[5]; qg[3] = goal_state[6];
    yaw_g = atan2(2.0*(qg[0]*qg[3] + qg[1]*qg[2]), 1.0 - 2.0*(qg[2]*qg[2] + qg[3]*qg[3]));
    for (i = 0; i < CCMPC_NX; ++i) {
        xc[i] = x_hat[i];
        X_out[0][i] = x_hat[i];
    }
    for (k = 0; k < CCMPC_HORIZON; ++k) {
        double roll, pitch, yaw, dg, axb, ayb, rd, pd, yaw_tgt, ye;
        double pe[3], vd[3], ad[3], uk[4];
        ccmpc_quat_to_euler(&xc[6], &roll, &pitch, &yaw);
        pe[0] = goal_state[0] - xc[0];
        pe[1] = goal_state[1] - xc[1];
        pe[2] = goal_state[2] - xc[2];
        dg = ccmpc_norm3(pe);
        if (dg > 1.2) {
            double sc = 1.20 / dg;
            vd[0] = sc * pe[0]; vd[1] = sc * pe[1]; vd[2] = sc * pe[2];
        } else {
            vd[0] = 0.90 * pe[0]; vd[1] = 0.90 * pe[1]; vd[2] = 0.90 * pe[2];
        }
        ad[0] = 2.2 * (vd[0] - xc[3]);
        ad[1] = 2.2 * (vd[1] - xc[4]);
        ad[2] = 3.5 * pe[2] - 2.4 * xc[5];
        axb =  cos(yaw)*ad[0] + sin(yaw)*ad[1];
        ayb = -sin(yaw)*ad[0] + cos(yaw)*ad[1];
        rd = ccmpc_clamp(-ayb / CCMPC_G, -0.25, 0.25);
        pd = ccmpc_clamp( axb / CCMPC_G, -0.25, 0.25);
        yaw_tgt = compute_d_look_yaw_ref(xc[0], xc[1], xc[3], xc[4], goal_state, goal_state, yaw_g);
        ye = atan2(sin(yaw_tgt - yaw), cos(yaw_tgt - yaw));
        uk[0] = ccmpc_clamp(CCMPC_MASS * ad[2], CCMPC_U_LB_0, CCMPC_U_UB_0);
        uk[1] = ccmpc_clamp(0.0045*(rd - roll)  - 0.0009*xc[10], CCMPC_U_LB_RP,  CCMPC_U_UB_RP);
        uk[2] = ccmpc_clamp(0.0045*(pd - pitch) - 0.0009*xc[11], CCMPC_U_LB_RP,  CCMPC_U_UB_RP);
        uk[3] = ccmpc_clamp(0.0006*ye           - 0.0003*xc[12], CCMPC_U_LB_YAW, CCMPC_U_UB_YAW);
        U_out[k][0] = uk[0]; U_out[k][1] = uk[1]; U_out[k][2] = uk[2]; U_out[k][3] = uk[3];
        quad_rk4_step(xc, uk, CCMPC_MPC_DT, xc);
        for (i = 0; i < CCMPC_NX; ++i) X_out[k + 1][i] = xc[i];
    }
}

void joint_nmpc_build_seed_states(
    const CcmpcNmpcState *st,
    const double x_hat[CCMPC_NX],
    const double goal_state[7],
    double seed_states[CCMPC_STEPS][CCMPC_NX]
) {
    int k, i;
    if (st->has_u_prev) {
        double xc[CCMPC_NX];
        for (i = 0; i < CCMPC_NX; ++i) {
            seed_states[0][i] = x_hat[i];
            xc[i] = x_hat[i];
        }
        for (k = 0; k < CCMPC_HORIZON; ++k) {
            int src_u = (k + 1 < CCMPC_HORIZON) ? (k + 1) : (CCMPC_HORIZON - 1);
            quad_rk4_step(xc, st->U_prev[src_u], CCMPC_MPC_DT, xc);
            for (i = 0; i < CCMPC_NX; ++i) seed_states[k + 1][i] = xc[i];
        }
        return;
    }

    {
        double U_tmp[CCMPC_HORIZON][CCMPC_NU];
        build_t0_pd_controls(x_hat, goal_state, U_tmp, seed_states);
    }
}

static void guidance_warmstart_generator(
    CcmpcNmpcState *st,
    const double goal_state[7],
    const CcmpcHorizonContext *hctx,
    const double x_hat[CCMPC_NX],
    double pg_out[3],
    double U_init[CCMPC_HORIZON][CCMPC_NU]
) {
    double p_start[3], pg_full[3], qg[4], seg[3], dir[3], pg[3];
    double x0[CCMPC_NX], b[6];
    double L, s_proj, yaw_g;
    double xc[13];
    double dt = CCMPC_MPC_DT;
    int s, i, k;

    env_get_start_state(x0);
    env_get_corridor_bounds(b);

    p_start[0] = x0[0]; p_start[1] = x0[1]; p_start[2] = x0[2];
    sync_ablation_from_state(st);
    pg_full[0] = goal_state[0]; pg_full[1] = goal_state[1]; pg_full[2] = goal_state[2];
    qg[0] = goal_state[3]; qg[1] = goal_state[4]; qg[2] = goal_state[5]; qg[3] = goal_state[6];

    seg[0] = pg_full[0] - p_start[0];
    seg[1] = pg_full[1] - p_start[1];
    seg[2] = pg_full[2] - p_start[2];
    L = ccmpc_norm3(seg);
    if (L < 1.0e-6) L = 1.0e-6;
    dir[0] = seg[0] / L; dir[1] = seg[1] / L; dir[2] = seg[2] / L;

    s_proj = (x_hat[0] - p_start[0])*dir[0] + (x_hat[1] - p_start[1])*dir[1] + (x_hat[2] - p_start[2])*dir[2];
    if (s_proj > st->s_prog) st->s_prog = ccmpc_clamp(s_proj, 0.0, L);

    compute_corridor_dp_subgoal(st, x_hat, p_start, pg_full, hctx, b, pg);
    if (st->guide_off) for (k = 0; k < 3; ++k) pg[k] = pg_full[k];
    for (k = 0; k < 3; ++k) st->guide_p[k] = pg[k];
    pg_out[0] = pg[0]; pg_out[1] = pg[1]; pg_out[2] = pg[2];

    yaw_g = atan2(2.0*(qg[0]*qg[3] + qg[1]*qg[2]), 1.0 - 2.0*(qg[2]*qg[2] + qg[3]*qg[3]));
    for (i = 0; i < 13; ++i) xc[i] = x_hat[i];

    for (k = 0; k < CCMPC_HORIZON; ++k) {
        double roll, pitch, yaw;
        double pe[3], vd[3], ad[3];
        double dg, axb, ayb, rd, pd, yaw_tgt, ye;
        double uk[4];

        ccmpc_quat_to_euler(&xc[6], &roll, &pitch, &yaw);
        pe[0] = pg[0] - xc[0]; pe[1] = pg[1] - xc[1]; pe[2] = pg[2] - xc[2];
        dg = ccmpc_norm3(pe);
        if (dg > 1.2) {
            double sc = 1.35 / dg;
            vd[0] = sc*pe[0]; vd[1] = sc*pe[1]; vd[2] = sc*pe[2];
        } else {
            vd[0] = 0.95*pe[0]; vd[1] = 0.95*pe[1]; vd[2] = 0.95*pe[2];
        }
        ad[0] = 2.5 * (vd[0] - xc[3]);
        ad[1] = 2.5 * (vd[1] - xc[4]);
        ad[2] = 4.0 * pe[2] - 2.6 * xc[5];

        for (s = 0; g_abl.enable_apf && s < CCMPC_K_SLOTS; ++s) {
            const double *po;
            double nd[3], d_surf, sig_est, rs, ir;
            if (!hctx->slot_active[s]) continue;
            po = hctx->slot_pred[s][k + 1];
            d_surf = ellip_surface_dist_and_normal(xc, po, hctx->slot_semi_axes[s],
                                                   hctx->slot_yaw_rad[s], CCMPC_DRONE_R, nd);
            if (d_surf < 2.0) {
                double df = sqrt((pg_full[0]-xc[0])*(pg_full[0]-xc[0]) +
                                 (pg_full[1]-xc[1])*(pg_full[1]-xc[1]) +
                                 (pg_full[2]-xc[2])*(pg_full[2]-xc[2]));
                double t_df = df / 0.8;
                double rad_xy = 0.5 * (hctx->slot_semi_axes[s][0] + hctx->slot_semi_axes[s][1]) + CCMPC_INFLATION_M;
                sig_est = hctx->slot_sigma_w[k + 1][s] * rad_xy;
                if (sig_est > 0.35) sig_est = 0.35;
                if (t_df > 1.0) t_df = 1.0;
                rs = CCMPC_SAFETY_MARGIN + 2.0 * sig_est;
                ir = rs + 0.30 * t_df;
                if (d_surf < ir) {
                    double tz = 0.30;
                    double t1[3], t2[3], pe_u[3], p1[3], p2[3], tg[3];
                    double n1, n2, dg_s, fs1, fs2, sc1, sc2, pen, gain_r;
                    if (hctx->slot_semi_axes[s][2] < 0.72) {
                        tz = (xc[2] >= po[2] - 0.05) ? 0.55 : -0.45;
                    }
                    t1[0] = -nd[1]; t1[1] = nd[0]; t1[2] = tz;
                    n1 = ccmpc_norm3(t1); if (n1 < 1e-6) n1 = 1e-6;
                    t1[0] /= n1; t1[1] /= n1; t1[2] /= n1;
                    t2[0] =  nd[1]; t2[1] = -nd[0]; t2[2] = tz;
                    n2 = ccmpc_norm3(t2); if (n2 < 1e-6) n2 = 1e-6;
                    t2[0] /= n2; t2[1] /= n2; t2[2] /= n2;
                    dg_s = dg > 0.1 ? dg : 0.1;
                    pe_u[0] = pe[0] / dg_s; pe_u[1] = pe[1] / dg_s; pe_u[2] = pe[2] / dg_s;
                    p1[0] = xc[0] + 0.85*t1[0]; p1[1] = xc[1] + 0.85*t1[1]; p1[2] = xc[2] + 0.85*t1[2];
                    p2[0] = xc[0] + 0.85*t2[0]; p2[1] = xc[1] + 0.85*t2[1]; p2[2] = xc[2] + 0.85*t2[2];
                    fs1 = probe_free_slots(p1, hctx, k + 1, s);
                    fs2 = probe_free_slots(p2, hctx, k + 1, s);
                    sc1 = ccmpc_dot(t1, pe_u, 3) + 1.2 * ccmpc_clamp(fs1, 0.0, 1.5);
                    sc2 = ccmpc_dot(t2, pe_u, 3) + 1.2 * ccmpc_clamp(fs2, 0.0, 1.5);
                    if (sc1 >= sc2) {
                        tg[0] = t1[0]; tg[1] = t1[1]; tg[2] = t1[2];
                    } else {
                        tg[0] = t2[0]; tg[1] = t2[1]; tg[2] = t2[2];
                    }
                    pen = (ir - d_surf) / ((d_surf - CCMPC_SAFETY_MARGIN + 0.16) > 0.12 ? (d_surf - CCMPC_SAFETY_MARGIN + 0.16) : 0.12);
                    gain_r = (4.4 * pen < 7.2) ? (4.4 * pen) : 7.2;
                    ad[0] += gain_r * (0.65*nd[0] + 0.35*tg[0]);
                    ad[1] += gain_r * (0.65*nd[1] + 0.35*tg[1]);
                    ad[2] += gain_r * (0.65*nd[2] + 0.35*tg[2]);
                }
            }
        }

        if (xc[0] < b[0] + 0.35) ad[0] += 4.5 * ((b[0] + 0.35) - xc[0]);
        if (xc[0] > b[1] - 0.35) ad[0] -= 4.5 * (xc[0] - (b[1] - 0.35));
        if (xc[2] < b[4] + 0.35) ad[2] += 5.0 * ((b[4] + 0.35) - xc[2]);
        if (xc[2] > b[5] - 0.35) ad[2] -= 5.0 * (xc[2] - (b[5] - 0.35));

        axb =  cos(yaw)*ad[0] + sin(yaw)*ad[1];
        ayb = -sin(yaw)*ad[0] + cos(yaw)*ad[1];
        {
            double vb_fwd = cos(yaw)*xc[3] + sin(yaw)*xc[4];
            double tilt_lim = (vb_fwd < -0.25) ? 0.44 : 0.28;
            if (dg > 0.45 && vb_fwd <= 0.10 && axb < -0.25) {
                axb = -0.25;
            }
            rd = ccmpc_clamp(-ayb / CCMPC_G, -tilt_lim, tilt_lim);
            pd = ccmpc_clamp( axb / CCMPC_G, -tilt_lim, tilt_lim);
        }

        yaw_tgt = compute_d_look_yaw_ref(xc[0], xc[1], xc[3], xc[4], pg, pg_full, yaw_g);
        ye = atan2(sin(yaw_tgt - yaw), cos(yaw_tgt - yaw));

        uk[0] = ccmpc_clamp(CCMPC_MASS * ad[2], CCMPC_U_LB_0, CCMPC_U_UB_0);
        uk[1] = ccmpc_clamp(0.0045*(rd - roll)  - 0.0009*xc[10], CCMPC_U_LB_RP,  CCMPC_U_UB_RP);
        uk[2] = ccmpc_clamp(0.0045*(pd - pitch) - 0.0009*xc[11], CCMPC_U_LB_RP,  CCMPC_U_UB_RP);
        uk[3] = ccmpc_clamp(0.0006*ye           - 0.0003*xc[12], CCMPC_U_LB_YAW, CCMPC_U_UB_YAW);

        U_init[k][0] = uk[0]; U_init[k][1] = uk[1]; U_init[k][2] = uk[2]; U_init[k][3] = uk[3];
        quad_rk4_step(xc, uk, dt, xc);
    }
}

/* 3-branch Left / Right / Over-Top homotopy sine seed (Eq. 24) */
static void roll_homotopy_branch(
    const double x_hat[CCMPC_NX],
    const double pg[3],
    const double g_full[3],
    const double qg[4],
    const double off[3],
    double U_out[CCMPC_HORIZON][CCMPC_NU]
) {
    double xc[13];
    double yaw_g = atan2(2.0*(qg[0]*qg[3] + qg[1]*qg[2]), 1.0 - 2.0*(qg[2]*qg[2] + qg[3]*qg[3]));
    double dt = CCMPC_MPC_DT;
    int i, k;

    for (i = 0; i < 13; ++i) xc[i] = x_hat[i];
    for (k = 0; k < CCMPC_HORIZON; ++k) {
        double frac = (double)(k + 1) / (double)CCMPC_HORIZON;
        double ramp = sin(0.5 * CCMPC_PI * frac);
        double wp_k[3], pe[3], vd[3], ad[3], uk[4];
        double roll, pitch, yaw, dg, axb, ayb, rd, pd, yaw_tgt, ye;

        wp_k[0] = pg[0] + ramp * off[0];
        wp_k[1] = pg[1] + ramp * off[1];
        wp_k[2] = pg[2] + ramp * off[2];
        pe[0] = wp_k[0] - xc[0]; pe[1] = wp_k[1] - xc[1]; pe[2] = wp_k[2] - xc[2];
        dg = ccmpc_norm3(pe);
        if (dg > 1.2) {
            double sc = 1.35 / dg;
            vd[0] = sc*pe[0]; vd[1] = sc*pe[1]; vd[2] = sc*pe[2];
        } else {
            vd[0] = 0.95*pe[0]; vd[1] = 0.95*pe[1]; vd[2] = 0.95*pe[2];
        }
        ad[0] = 2.6 * (vd[0] - xc[3]);
        ad[1] = 2.6 * (vd[1] - xc[4]);
        ad[2] = 4.0 * pe[2] - 2.6 * xc[5];

        ccmpc_quat_to_euler(&xc[6], &roll, &pitch, &yaw);
        axb =  cos(yaw)*ad[0] + sin(yaw)*ad[1];
        ayb = -sin(yaw)*ad[0] + cos(yaw)*ad[1];
        {
            double vb_fwd = cos(yaw)*xc[3] + sin(yaw)*xc[4];
            double tilt_lim = (vb_fwd < -0.25) ? 0.44 : 0.28;
            if (dg > 0.45 && vb_fwd <= 0.10 && axb < -0.25) {
                axb = -0.25;
            }
            rd = ccmpc_clamp(-ayb / CCMPC_G, -tilt_lim, tilt_lim);
            pd = ccmpc_clamp( axb / CCMPC_G, -tilt_lim, tilt_lim);
        }
        yaw_tgt = compute_d_look_yaw_ref(xc[0], xc[1], xc[3], xc[4], wp_k, g_full, yaw_g);
        ye = atan2(sin(yaw_tgt - yaw), cos(yaw_tgt - yaw));

        uk[0] = ccmpc_clamp(CCMPC_MASS * ad[2], CCMPC_U_LB_0, CCMPC_U_UB_0);
        uk[1] = ccmpc_clamp(0.0045*(rd - roll)  - 0.0009*xc[10], CCMPC_U_LB_RP,  CCMPC_U_UB_RP);
        uk[2] = ccmpc_clamp(0.0045*(pd - pitch) - 0.0009*xc[11], CCMPC_U_LB_RP,  CCMPC_U_UB_RP);
        uk[3] = ccmpc_clamp(0.0006*ye           - 0.0003*xc[12], CCMPC_U_LB_YAW, CCMPC_U_UB_YAW);

        U_out[k][0] = uk[0]; U_out[k][1] = uk[1]; U_out[k][2] = uk[2]; U_out[k][3] = uk[3];
        quad_rk4_step(xc, uk, dt, xc);
    }
}

static void roll_trajectory(const double x0[CCMPC_NX],
                            const double U[CCMPC_HORIZON][CCMPC_NU],
                            double dt,
                            double X[CCMPC_STEPS][CCMPC_NX]) {
    int k, i;
    for (i = 0; i < CCMPC_NX; ++i) X[0][i] = x0[i];
    for (k = 0; k < CCMPC_HORIZON; ++k) {
        quad_rk4_step(X[k], U[k], dt, X[k + 1]);
    }
}

static double c1_hinge_penalty(
    double g,
    double w1,
    double eta,
    double w2,
    double *dp,
    double *dpp
) {
    if (g <= 0.0) {
        *dp = 0.0;
        *dpp = 0.0;
        return 0.0;
    }
    if (g < eta) {
        double k1 = w1 / eta;
        *dp = k1 * g + 2.0 * w2 * g;
        *dpp = k1 + 2.0 * w2;
        return (0.5 * k1 + w2) * g * g;
    }
    *dp = w1 + 2.0 * w2 * g;
    *dpp = 2.0 * w2;
    return w1 * (g - 0.5 * eta) + w2 * g * g;
}

static void build_traj_fov_normals(
    const double X[CCMPC_STEPS][CCMPC_NX],
    double fov_n_out[CCMPC_HORIZON][5][3]
) {
    double th = tan(0.5 * CCMPC_HFOV_DEG * (CCMPC_PI / 180.0));
    double tv = tan(0.5 * CCMPC_VFOV_DEG * (CCMPC_PI / 180.0));
    double ih = 1.0 / sqrt(th * th + 1.0);
    double iv = 1.0 / sqrt(tv * tv + 1.0);
    double n_b[5][3];
    int k, f;
    n_b[0][0] = -th * ih; n_b[0][1] =  ih; n_b[0][2] = 0.0;
    n_b[1][0] = -th * ih; n_b[1][1] = -ih; n_b[1][2] = 0.0;
    n_b[2][0] = -tv * iv; n_b[2][1] = 0.0; n_b[2][2] =  iv;
    n_b[3][0] = -tv * iv; n_b[3][1] = 0.0; n_b[3][2] = -iv;
    n_b[4][0] =  1.0;     n_b[4][1] = 0.0; n_b[4][2] = 0.0;
    for (k = 0; k < CCMPC_HORIZON; ++k) {
        double R_wb[9];
        ccmpc_quat_to_rot(&X[k][6], R_wb);
        for (f = 0; f < 5; ++f) {
            fov_n_out[k][f][0] = R_wb[0]*n_b[f][0] + R_wb[1]*n_b[f][1] + R_wb[2]*n_b[f][2];
            fov_n_out[k][f][1] = R_wb[3]*n_b[f][0] + R_wb[4]*n_b[f][1] + R_wb[5]*n_b[f][2];
            fov_n_out[k][f][2] = R_wb[6]*n_b[f][0] + R_wb[7]*n_b[f][1] + R_wb[8]*n_b[f][2];
        }
    }
}

static double compute_fov_max_viol(
    const double X[CCMPC_STEPS][CCMPC_NX],
    const CcmpcHorizonContext *hctx
) {
    double fov_n_cur[CCMPC_HORIZON][5][3];
    double max_v = 0.0;
    int k, f;
    (void)hctx;
    build_traj_fov_normals(X, fov_n_cur);
    for (k = 0; k < CCMPC_HORIZON; ++k) {
        double dx = X[k + 1][0] - X[k][0];
        double dy = X[k + 1][1] - X[k][1];
        double dz = X[k + 1][2] - X[k][2];
        for (f = 0; f < 5; ++f) {
            double rhs_f = (f < 4) ? CCMPC_FOV_APEX_TOL : CCMPC_RANGE_MAX;
            double vf = fov_n_cur[k][f][0] * dx
                      + fov_n_cur[k][f][1] * dy
                      + fov_n_cur[k][f][2] * dz
                      - rhs_f;
            if (vf > max_v) max_v = vf;
        }
    }
    return max_v;
}

static void compute_q_tgt_seq(
    const CcmpcNmpcState *st,
    const CcmpcHorizonContext *hctx,
    const double pg[3],
    const double g_full[3],
    const double qg[4],
    double yaw_g,
    double q_tgt_seq[CCMPC_STEPS][4],
    double *yaw_step1_out
) {
    double max_step0 = 12.0 * (CCMPC_PI / 180.0);
    double max_step_h = 8.0 * (CCMPC_PI / 180.0);
    double prev_yr = st->has_target_yaw ? st->prev_target_yaw : yaw_g;
    int k;

    for (k = 0; k < CCMPC_STEPS; ++k) {
        int k_la = (k + 3 < CCMPC_STEPS) ? (k + 3) : (CCMPC_STEPS - 1);
        double px = hctx->seed_states[k][0];
        double py = hctx->seed_states[k][1];
        double vx = hctx->seed_states[k_la][3];
        double vy = hctx->seed_states[k_la][4];
        double dx_f = g_full[0] - px;
        double dy_f = g_full[1] - py;
        double dist_f = sqrt(dx_f * dx_f + dy_f * dy_f);
        if (dist_f > 0.65) {
            double yr_raw = compute_d_look_yaw_ref(px, py, vx, vy, pg, g_full, yaw_g);
            double yr = yr_raw;
            if (k == 0 && st->has_target_yaw) {
                double dyaw = atan2(sin(yr_raw - prev_yr), cos(yr_raw - prev_yr));
                dyaw = ccmpc_clamp(dyaw, -max_step0, max_step0);
                yr = prev_yr + dyaw;
            } else if (k > 0) {
                double dyaw = atan2(sin(yr_raw - prev_yr), cos(yr_raw - prev_yr));
                dyaw = ccmpc_clamp(dyaw, -max_step_h, max_step_h);
                yr = prev_yr + dyaw;
            }
            prev_yr = yr;
            q_tgt_seq[k][0] = cos(0.5 * yr);
            q_tgt_seq[k][1] = 0.0;
            q_tgt_seq[k][2] = 0.0;
            q_tgt_seq[k][3] = sin(0.5 * yr);
        } else {
            prev_yr = yaw_g;
            q_tgt_seq[k][0] = qg[0];
            q_tgt_seq[k][1] = qg[1];
            q_tgt_seq[k][2] = qg[2];
            q_tgt_seq[k][3] = qg[3];
        }
        if (k == 0) *yaw_step1_out = prev_yr;
    }
}

static int build_active_cell_list(
    const CcmpcHorizonContext *hctx,
    int act_k[CCMPC_HORIZON * CCMPC_K_SLOTS],
    int act_s[CCMPC_HORIZON * CCMPC_K_SLOTS]
) {
    int cnt = 0, k, s;
    for (k = 0; k < CCMPC_HORIZON; ++k) {
        for (s = 0; s < CCMPC_K_SLOTS; ++s) {
            if (hctx->slot_active[s] && hctx->slot_sigma_w[k + 1][s] > 1.0e-12) {
                act_k[cnt] = k;
                act_s[cnt] = s;
                cnt++;
            }
        }
    }
    return cnt;
}

static void get_delta_bounds(
    int n_active,
    double *d_min_out,
    double *d_max_out,
    double *eps_cap_out
) {
    double eps_cap = CCMPC_TOTAL_EPS - 1.0e-12;
    double denom = (n_active > 0) ? (double)n_active : 1.0;
    double d_min_cap = 0.25 * eps_cap / denom;
    double d_min = (CCMPC_DELTA_MIN < d_min_cap) ? CCMPC_DELTA_MIN : d_min_cap;
    double d_max = ccmpc_clamp(CCMPC_DELTA_MAX, d_min, eps_cap < 0.49 ? eps_cap : 0.49);
    *d_min_out = d_min;
    *d_max_out = d_max;
    *eps_cap_out = eps_cap;
}

/* Exact D_delta^{-1}-weighted bisection projection onto capped simplex */
static void project_delta_weighted_simplex(
    const double delta[CCMPC_HORIZON][CCMPC_K_SLOTS],
    const double gdelta[CCMPC_HORIZON][CCMPC_K_SLOTS],
    const double hdelta[CCMPC_HORIZON][CCMPC_K_SLOTS],
    const int act_k[CCMPC_HORIZON * CCMPC_K_SLOTS],
    const int act_s[CCMPC_HORIZON * CCMPC_K_SLOTS],
    int n_act,
    double alpha,
    double d_min,
    double d_max,
    double eps_cap,
    double out_delta[CCMPC_HORIZON][CCMPC_K_SLOTS]
) {
    double w_act[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double v_act[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double sum0 = 0.0;
    double nu_lo = 0.0, nu_hi = 0.0;
    int i, it;

    memset(out_delta, 0, sizeof(double) * CCMPC_HORIZON * CCMPC_K_SLOTS);
    if (n_act <= 0) return;

    for (i = 0; i < n_act; ++i) {
        int k = act_k[i];
        int s = act_s[i];
        double hval = (hdelta[k][s] > 4.0) ? hdelta[k][s] : 4.0;
        double wk = alpha / hval;
        double vk = delta[k][s] - wk * gdelta[k][s];
        double ck = ccmpc_clamp(vk, d_min, d_max);
        w_act[i] = wk;
        v_act[i] = vk;
        out_delta[k][s] = ck;
        sum0 += ck;
    }

    if (sum0 <= eps_cap) {
        return;
    }

    for (i = 0; i < n_act; ++i) {
        double cand = (v_act[i] - d_min) / w_act[i];
        if (cand > nu_hi) nu_hi = cand;
    }

    for (it = 0; it < 36; ++it) {
        double nu_mid = 0.5 * (nu_lo + nu_hi);
        double sum_mid = 0.0;
        for (i = 0; i < n_act; ++i) {
            sum_mid += ccmpc_clamp(v_act[i] - nu_mid * w_act[i], d_min, d_max);
        }
        if (sum_mid > eps_cap) {
            nu_lo = nu_mid;
        } else {
            nu_hi = nu_mid;
        }
    }

    for (i = 0; i < n_act; ++i) {
        out_delta[act_k[i]][act_s[i]] = ccmpc_clamp(v_act[i] - nu_hi * w_act[i], d_min, d_max);
    }
}

static void init_risk_matrix(
    const CcmpcNmpcState *st,
    const CcmpcHorizonContext *hctx,
    const int act_k[CCMPC_HORIZON * CCMPC_K_SLOTS],
    const int act_s[CCMPC_HORIZON * CCMPC_K_SLOTS],
    int n_act,
    double deltas[CCMPC_HORIZON][CCMPC_K_SLOTS]
) {
    double d_min, d_max, eps_cap;
    double uni_val;
    int k, s, ps;

    get_delta_bounds(n_act, &d_min, &d_max, &eps_cap);
    uni_val = (n_act > 0) ? ccmpc_clamp(eps_cap / (double)n_act, d_min, d_max) : 0.0;

    if (st->risk_mode == CCMPC_RISK_MODE_UNIFORM || !st->has_delta_prev) {
        for (k = 0; k < CCMPC_HORIZON; ++k) {
            for (s = 0; s < CCMPC_K_SLOTS; ++s) {
                if (hctx->slot_active[s] && hctx->slot_sigma_w[k + 1][s] > 1.0e-12) {
                    deltas[k][s] = uni_val;
                } else {
                    deltas[k][s] = 0.0;
                }
            }
        }
        return;
    }

    /* Warm-start shift in OPTIMIZED mode matching track IDs */
    for (s = 0; s < CCMPC_K_SLOTS; ++s) {
        int tid = hctx->slot_track_id[s];
        int match_ps = -1;
        if (!hctx->slot_active[s]) {
            for (k = 0; k < CCMPC_HORIZON; ++k) deltas[k][s] = 0.0;
            continue;
        }
        if (tid >= 0) {
            for (ps = 0; ps < CCMPC_K_SLOTS; ++ps) {
                if (st->prev_slot_ids[ps] == tid) {
                    match_ps = ps;
                    break;
                }
            }
        }
        for (k = 0; k < CCMPC_HORIZON; ++k) {
            if (hctx->slot_sigma_w[k + 1][s] <= 1.0e-12) {
                deltas[k][s] = 0.0;
            } else if (match_ps >= 0) {
                int src_k = (k + 1 < CCMPC_HORIZON) ? (k + 1) : (CCMPC_HORIZON - 1);
                double pv = st->delta_prev[src_k][match_ps];
                deltas[k][s] = (pv >= 0.0 && pv <= 1.0)
                    ? ccmpc_clamp(pv, d_min, d_max)
                    : uni_val;
            } else {
                deltas[k][s] = uni_val;
            }
        }
    }
    {
        double zero_g[CCMPC_HORIZON][CCMPC_K_SLOTS];
        double four_h[CCMPC_HORIZON][CCMPC_K_SLOTS];
        double proj[CCMPC_HORIZON][CCMPC_K_SLOTS];
        for (k = 0; k < CCMPC_HORIZON; ++k) {
            for (s = 0; s < CCMPC_K_SLOTS; ++s) {
                zero_g[k][s] = 0.0;
                four_h[k][s] = 4.0;
            }
        }
        project_delta_weighted_simplex(deltas, zero_g, four_h, act_k, act_s, n_act, 1.0, d_min, d_max, eps_cap, proj);
        memcpy(deltas, proj, sizeof(proj));
    }
}

static void compute_z_req_matrix(
    const CcmpcHorizonContext *hctx,
    const double delta_fixed[CCMPC_HORIZON][CCMPC_K_SLOTS],
    double z_req[CCMPC_HORIZON][CCMPC_K_SLOTS]
) {
    double sqrt2 = 1.41421356237309504880;
    int k, s;

    for (k = 0; k < CCMPC_HORIZON; ++k) {
        for (s = 0; s < CCMPC_K_SLOTS; ++s) {
            if (!hctx->slot_active[s] || hctx->slot_sigma_w[k + 1][s] <= 1.0e-12) {
                z_req[k][s] = 0.0;
            } else {
                double dv = ccmpc_clamp(delta_fixed[k][s], 1.0e-9, 0.499999);
                z_req[k][s] = sqrt2 * ccmpc_erfinv(1.0 - 2.0 * dv);
            }
        }
    }
}

static double fast_erfc_n(double x, int n_ser, int n_cf) {
    double inv_sqrt_pi = 0.56418958354775628695;
    if (x < 0.0) {
        return 2.0 - fast_erfc_n(-x, n_ser, n_cf);
    }
    if (x < 2.0) {
        double x2 = x * x;
        double term = x;
        double sum = x;
        double denom = 1.0;
        int k;
        for (k = 0; k < n_ser; ++k) {
            denom += 2.0;
            term *= (2.0 * x2) / denom;
            sum += term;
        }
        return 1.0 - (2.0 * inv_sqrt_pi * exp(-x2) * sum);
    }
    {
        double cf = 0.0;
        int k;
        for (k = n_cf; k >= 1; --k) {
            cf = (0.5 * (double)k) / (x + cf);
        }
        return (inv_sqrt_pi * exp(-x * x)) / (x + cf);
    }
}

static double fast_erfc(double x) {
    return fast_erfc_n(x, 26, 16);
}

static double al_term(double lam, double rho, double g, double *q_pos_out) {
    double q = lam + rho * g;
    double q_pos = (q > 0.0) ? q : 0.0;
    if (q_pos_out) *q_pos_out = q_pos;
    return 0.5 * (q_pos * q_pos - lam * lam) / rho;
}

static double compute_traj_sum_risk(
    const double X[CCMPC_STEPS][CCMPC_NX],
    const CcmpcHorizonContext *hctx
) {
    double inv_sqrt2 = 0.70710678118654752440;
    double sr = 0.0;
    int k, s;
    for (k = 1; k < CCMPC_STEPS; ++k) {
        for (s = 0; s < CCMPC_K_SLOTS; ++s) {
            double sw = hctx->slot_sigma_w[k][s];
            double y[3], dw, z;
            if (!hctx->slot_active[s] || sw <= 1.0e-12) continue;
            compute_whitened_dist(X[k], hctx->slot_pred[s][k], hctx->slot_s_mat[s], y, &dw);
            z = (dw - 1.0) / sw;
            if (z <= 6.5) sr += 0.5 * fast_erfc(z * inv_sqrt2);
        }
    }
    return sr;
}

static double cost_only(
    const double X[CCMPC_STEPS][CCMPC_NX],
    const double U[CCMPC_HORIZON][CCMPC_NU],
    const double delta[CCMPC_HORIZON][CCMPC_K_SLOTS],
    const double pg[3],
    const CcmpcHorizonContext *hctx,
    const double z_req_mat[CCMPC_HORIZON][CCMPC_K_SLOTS],
    const double q_tgt_seq[CCMPC_STEPS][4],
    const double fov_n_cur[CCMPC_HORIZON][5][3],
    const int slot_is_dyn[CCMPC_K_SLOTS],
    int risk_mode
) {
    double b[6];
    double x_lo, x_hi, z_lo, z_hi;
    double wp[3] = {2.2, 2.2, 3.0};
    double wv[3] = {1.5, 1.5, 1.8};
    double wa = 80.0;
    double wr[3] = {2.0, 2.0, 0.5};
    double rc[4] = {0.05, 10.0, 10.0, 5.0};
    double rdu[4] = {0.05, 120.0, 120.0, 20.0};
    double wk_core_arr[CCMPC_HORIZON];
    double inv_sqrt2 = 0.70710678118654752440;
    double J = 0.0;
    int k, s, j, f;

    env_get_corridor_bounds(b);
    x_lo = b[0] + 0.30; x_hi = b[1] - 0.30;
    z_lo = b[4] + 0.28; z_hi = b[5] - 0.28;
    for (k = 0; k < CCMPC_HORIZON; ++k) {
        wk_core_arr[k] = 1.0 + 1.5 * exp(-0.35 * (double)k);
    }

    for (k = 0; k < CCMPC_STEPS; ++k) {
        double sc = (k == CCMPC_HORIZON) ? 6.0 : 1.0;
        double qd, e_term = 0.0, r33;

        qd = X[k][6]*q_tgt_seq[k][0] + X[k][7]*q_tgt_seq[k][1]
           + X[k][8]*q_tgt_seq[k][2] + X[k][9]*q_tgt_seq[k][3];
        for (j = 0; j < 3; ++j) {
            double ep = X[k][j] - pg[j];
            e_term += wp[j]*ep*ep + wv[j]*X[k][3+j]*X[k][3+j] + wr[j]*X[k][10+j]*X[k][10+j];
        }
        J += sc * (e_term + wa * (1.0 - qd * qd));
        if (k >= 1) {
            double v_spd = sqrt(X[k][3]*X[k][3] + X[k][4]*X[k][4] + X[k][5]*X[k][5] + 1.0e-8);
            if (v_spd > CCMPC_SPEED_CAP_MPS) {
                double dp_v, dpp_v;
                J += c1_hinge_penalty(v_spd - CCMPC_SPEED_CAP_MPS, 4000.0, 0.15, 2.0e4, &dp_v, &dpp_v);
            }
            if (X[k][4] < -0.20) {
                double ev = X[k][4] + 0.20;
                J += 10.0 * ev * ev;
            }
        }

        if (X[k][0] < x_lo) { double v = X[k][0] - x_lo; J += 3.0e5 * v * v; }
        if (X[k][0] > x_hi) { double v = X[k][0] - x_hi; J += 3.0e5 * v * v; }
        if (X[k][2] < z_lo) { double v = X[k][2] - z_lo; J += 3.0e5 * v * v; }
        if (X[k][2] > z_hi) { double v = X[k][2] - z_hi; J += 3.0e5 * v * v; }

        if (k >= 1) {
            r33 = X[k][6]*X[k][6] - X[k][7]*X[k][7] - X[k][8]*X[k][8] + X[k][9]*X[k][9];
            if (r33 < CCMPC_TILT_COS_MIN) {
                double vt = CCMPC_TILT_COS_MIN - r33;
                J += CCMPC_TILT_WEIGHT * vt * vt;
            }

            for (s = 0; s < CCMPC_K_SLOTS; ++s) {
                double y[3], dw, sig_w;
                if (!hctx->slot_active[s]) continue;
                compute_whitened_dist(X[k], hctx->slot_pred[s][k], hctx->slot_s_mat[s], y, &dw);
                sig_w = hctx->slot_sigma_w[k][s];

                if (sig_w > 1.0e-12) {
                    double dk = delta[k - 1][s];
                    double r_safe = 1.0 + z_req_mat[k - 1][s] * sig_w;
                    double gw = r_safe - dw;
                    double z = (dw - 1.0) / sig_w;
                    double dp, dpp;
                    if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED) {
                        J += 2.0 * dk * dk;
                    }
                    if (g_abl.enable_dist && gw > 0.0) {
                        J += c1_hinge_penalty(gw, 1700.0, 0.02, 1100.0, &dp, &dpp);
                    }
                    if (g_abl.enable_prob && z <= 6.5) {
                        double p_req = 0.5 * fast_erfc(z * inv_sqrt2);
                        double g = p_req - dk;
                        if (g_abl.enable_al) {
                            double lam_i = g_abl.al_lambda[k - 1][s];
                            double q_al = lam_i + g_abl.al_rho * g;
                            double q_pos = (q_al > 0.0) ? q_al : 0.0;
                            J += 0.5 * (q_pos * q_pos - lam_i * lam_i) / g_abl.al_rho;
                        } else if (g > 0.0) {
                            J += c1_hinge_penalty(g, 42000.0, 0.003, 4.5e5, &dp, &dpp);
                        }
                    } else if (g_abl.enable_prob && g_abl.enable_al) {
                        double lam_i = g_abl.al_lambda[k - 1][s];
                        double q_al = lam_i - g_abl.al_rho * dk;
                        double q_pos = (q_al > 0.0) ? q_al : 0.0;
                        J += 0.5 * (q_pos * q_pos - lam_i * lam_i) / g_abl.al_rho;
                    }
                }

                if (g_abl.core_weight > 0.0) {
                    double core_on = slot_is_dyn[s] ? (CCMPC_CORE_ONSET_W + 0.06) : CCMPC_CORE_ONSET_W;
                    if (dw < core_on) {
                        double gc = core_on - dw;
                        J += (wk_core_arr[k - 1] * g_abl.core_weight) * gc * gc;
                    }
                }
            }

            /* 5-plane body-fixed FOV frustum half-space constraint (trajectory-consistent X[k-1]->X[k]) */
            for (f = 0; g_abl.enable_fov && f < 5; ++f) {
                double rhs_f = (f < 4) ? CCMPC_FOV_APEX_TOL : CCMPC_RANGE_MAX;
                double vf = fov_n_cur[k - 1][f][0] * (X[k][0] - X[k - 1][0])
                          + fov_n_cur[k - 1][f][1] * (X[k][1] - X[k - 1][1])
                          + fov_n_cur[k - 1][f][2] * (X[k][2] - X[k - 1][2])
                          - rhs_f;
                double vf_eff = vf + 0.016;
                if (vf_eff > 0.0) {
                    double dp, dpp;
                    J += c1_hinge_penalty(vf_eff, 122000.0, 0.017, 1.25e6, &dp, &dpp);
                }
            }
        }
    }

    if (risk_mode == CCMPC_RISK_MODE_SUM && g_abl.sum_rho > 0.0) {
        J += al_term(g_abl.sum_lambda, g_abl.sum_rho, compute_traj_sum_risk(X, hctx) - CCMPC_TOTAL_EPS, NULL);
    }

    for (k = 0; k < CCMPC_HORIZON; ++k) {
        for (j = 0; j < CCMPC_NU; ++j) {
            J += rc[j] * U[k][j] * U[k][j];
            if (k < CCMPC_HORIZON - 1) {
                double duk = U[k + 1][j] - U[k][j];
                J += rdu[j] * duk * duk;
            }
        }
    }
    return J;
}

static double adj_grad(
    const double X[CCMPC_STEPS][CCMPC_NX],
    const double U[CCMPC_HORIZON][CCMPC_NU],
    const double delta[CCMPC_HORIZON][CCMPC_K_SLOTS],
    const double pg[3],
    const CcmpcHorizonContext *hctx,
    const double z_req_mat[CCMPC_HORIZON][CCMPC_K_SLOTS],
    const double q_tgt_seq[CCMPC_STEPS][4],
    const double fov_n_cur[CCMPC_HORIZON][5][3],
    const int slot_is_dyn[CCMPC_K_SLOTS],
    int risk_mode,
    double gU[CCMPC_HORIZON][CCMPC_NU],
    double gdelta[CCMPC_HORIZON][CCMPC_K_SLOTS],
    double hdelta[CCMPC_HORIZON][CCMPC_K_SLOTS]
) {
    double b[6];
    double x_lo, x_hi, z_lo, z_hi;
    double wp[3] = {2.2, 2.2, 3.0};
    double wv[3] = {1.5, 1.5, 1.8};
    double wa = 80.0;
    double wr[3] = {2.0, 2.0, 0.5};
    double rc[4] = {0.05, 10.0, 10.0, 5.0};
    double rdu[4] = {0.05, 120.0, 120.0, 20.0};
    double wk_core_arr[CCMPC_HORIZON];
    double dX[CCMPC_STEPS][CCMPC_NX];
    double lam[CCMPC_NX];
    double inv_sqrt2 = 0.70710678118654752440;
    double inv_sqrt2pi = 0.39894228040143267794;
    double J = 0.0;
    double q_sum = 0.0;
    int k, s, i, j, f;

    if (risk_mode == CCMPC_RISK_MODE_SUM && g_abl.sum_rho > 0.0) {
        J += al_term(g_abl.sum_lambda, g_abl.sum_rho, compute_traj_sum_risk(X, hctx) - CCMPC_TOTAL_EPS, &q_sum);
    }
    env_get_corridor_bounds(b);
    x_lo = b[0] + 0.30; x_hi = b[1] - 0.30;
    z_lo = b[4] + 0.28; z_hi = b[5] - 0.28;
    for (k = 0; k < CCMPC_HORIZON; ++k) {
        wk_core_arr[k] = 1.0 + 1.5 * exp(-0.35 * (double)k);
    }

    for (k = 0; k < CCMPC_HORIZON; ++k) {
        for (s = 0; s < CCMPC_K_SLOTS; ++s) {
            gdelta[k][s] = 0.0;
            hdelta[k][s] = 4.0;
        }
    }

    for (k = 0; k < CCMPC_STEPS; ++k) {
        double sc = (k == CCMPC_HORIZON) ? 6.0 : 1.0;
        double qd, e_term = 0.0;

        qd = X[k][6]*q_tgt_seq[k][0] + X[k][7]*q_tgt_seq[k][1]
           + X[k][8]*q_tgt_seq[k][2] + X[k][9]*q_tgt_seq[k][3];
        for (j = 0; j < 3; ++j) {
            double ep = X[k][j] - pg[j];
            e_term += wp[j]*ep*ep + wv[j]*X[k][3+j]*X[k][3+j] + wr[j]*X[k][10+j]*X[k][10+j];
            dX[k][j]     = sc * 2.0 * wp[j] * ep;
            dX[k][3 + j] = sc * 2.0 * wv[j] * X[k][3 + j];
            dX[k][10+ j] = sc * 2.0 * wr[j] * X[k][10 + j];
        }
        for (j = 0; j < 4; ++j) {
            dX[k][6 + j] = -sc * 2.0 * wa * qd * q_tgt_seq[k][j];
        }
        J += sc * (e_term + wa * (1.0 - qd * qd));
        if (k >= 1) {
            double v_spd = sqrt(X[k][3]*X[k][3] + X[k][4]*X[k][4] + X[k][5]*X[k][5] + 1.0e-8);
            if (v_spd > CCMPC_SPEED_CAP_MPS) {
                double dp_v, dpp_v, cv;
                J += c1_hinge_penalty(v_spd - CCMPC_SPEED_CAP_MPS, 4000.0, 0.15, 2.0e4, &dp_v, &dpp_v);
                cv = dp_v / v_spd;
                dX[k][3] += cv * X[k][3];
                dX[k][4] += cv * X[k][4];
                dX[k][5] += cv * X[k][5];
            }
            if (X[k][4] < -0.20) {
                double ev = X[k][4] + 0.20;
                J += 10.0 * ev * ev;
                dX[k][4] += 20.0 * ev;
            }
        }

        if (X[k][0] < x_lo) { double v = X[k][0] - x_lo; J += 3.0e5 * v * v; dX[k][0] += 6.0e5 * v; }
        if (X[k][0] > x_hi) { double v = X[k][0] - x_hi; J += 3.0e5 * v * v; dX[k][0] += 6.0e5 * v; }
        if (X[k][2] < z_lo) { double v = X[k][2] - z_lo; J += 3.0e5 * v * v; dX[k][2] += 6.0e5 * v; }
        if (X[k][2] > z_hi) { double v = X[k][2] - z_hi; J += 3.0e5 * v * v; dX[k][2] += 6.0e5 * v; }

        if (k >= 1) {
            double r33 = X[k][6]*X[k][6] - X[k][7]*X[k][7] - X[k][8]*X[k][8] + X[k][9]*X[k][9];
            if (r33 < CCMPC_TILT_COS_MIN) {
                double vt = CCMPC_TILT_COS_MIN - r33;
                double ct = -2.0 * CCMPC_TILT_WEIGHT * vt;
                J += CCMPC_TILT_WEIGHT * vt * vt;
                dX[k][6] += ct * ( 2.0 * X[k][6]);
                dX[k][7] += ct * (-2.0 * X[k][7]);
                dX[k][8] += ct * (-2.0 * X[k][8]);
                dX[k][9] += ct * ( 2.0 * X[k][9]);
            }

            for (s = 0; s < CCMPC_K_SLOTS; ++s) {
                double y[3], dw, sig_w, coeff = 0.0;
                if (!hctx->slot_active[s]) continue;
                compute_whitened_dist(X[k], hctx->slot_pred[s][k], hctx->slot_s_mat[s], y, &dw);
                sig_w = hctx->slot_sigma_w[k][s];

                if (sig_w > 1.0e-12) {
                    double dk = delta[k - 1][s];
                    double r_safe = 1.0 + z_req_mat[k - 1][s] * sig_w;
                    double gw = r_safe - dw;
                    double z = (dw - 1.0) / sig_w;
                    if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED) {
                        J += 2.0 * dk * dk;
                    }
                    if (g_abl.enable_dist && gw > 0.0) {
                        double dp_gw, dpp_gw;
                        J += c1_hinge_penalty(gw, 1700.0, 0.02, 1100.0, &dp_gw, &dpp_gw);
                        coeff += -dp_gw / dw;
                        if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED) {
                            double z_d = z_req_mat[k - 1][s];
                            double phi_d = inv_sqrt2pi * exp(-0.5 * z_d * z_d);
                            if (phi_d > 1.0e-12) {
                                gdelta[k - 1][s] -= (sig_w * dp_gw) / phi_d;
                            }
                        }
                    }
                    if (g_abl.enable_prob && z <= 6.5) {
                        double p_req = 0.5 * fast_erfc(z * inv_sqrt2);
                        double g = p_req - dk;
                        double dp = 0.0, dpp = 0.0;
                        if (g_abl.enable_al) {
                            double lam_i = g_abl.al_lambda[k - 1][s];
                            double q_al = lam_i + g_abl.al_rho * g;
                            double q_pos = (q_al > 0.0) ? q_al : 0.0;
                            J += 0.5 * (q_pos * q_pos - lam_i * lam_i) / g_abl.al_rho;
                            if (q_pos > 0.0) {
                                double dp_ddw = -(inv_sqrt2pi / sig_w) * exp(-0.5 * z * z);
                                dp = q_pos;
                                dpp = g_abl.al_rho;
                                coeff += (dp * dp_ddw) / dw;
                            }
                        } else if (g > 0.0) {
                            double dp_ddw = -(inv_sqrt2pi / sig_w) * exp(-0.5 * z * z);
                            J += c1_hinge_penalty(g, 42000.0, 0.003, 4.5e5, &dp, &dpp);
                            coeff += (dp * dp_ddw) / dw;
                        }
                        if (q_sum > 0.0) {
                            coeff += -q_sum * (inv_sqrt2pi / sig_w) * exp(-0.5 * z * z) / dw;
                        }
                        if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED) {
                            gdelta[k - 1][s] += -dp + 4.0 * dk;
                            hdelta[k - 1][s] = 4.0 + dpp;
                        }
                    } else {
                        if (g_abl.enable_prob && g_abl.enable_al) {
                            double lam_i = g_abl.al_lambda[k - 1][s];
                            double q_al = lam_i - g_abl.al_rho * dk;
                            double q_pos = (q_al > 0.0) ? q_al : 0.0;
                            J += 0.5 * (q_pos * q_pos - lam_i * lam_i) / g_abl.al_rho;
                            if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED) {
                                gdelta[k - 1][s] += -q_pos + 4.0 * dk;
                                hdelta[k - 1][s] = 4.0 + (q_pos > 0.0 ? g_abl.al_rho : 0.0);
                            }
                        } else if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED) {
                            gdelta[k - 1][s] += 4.0 * dk;
                            hdelta[k - 1][s] = 4.0;
                        }
                    }
                }

                if (g_abl.core_weight > 0.0) {
                    double core_on = slot_is_dyn[s] ? (CCMPC_CORE_ONSET_W + 0.06) : CCMPC_CORE_ONSET_W;
                    if (dw < core_on) {
                        double wk_core = wk_core_arr[k - 1];
                        double gc = core_on - dw;
                        J += (wk_core * g_abl.core_weight) * gc * gc;
                        coeff += -2.0 * (wk_core * g_abl.core_weight) * gc / dw;
                    }
                }

                if (coeff != 0.0) {
                    const double *S = hctx->slot_s_mat[s];
                    dX[k][0] += coeff * (S[0]*y[0] + S[1]*y[1] + S[2]*y[2]);
                    dX[k][1] += coeff * (S[3]*y[0] + S[4]*y[1] + S[5]*y[2]);
                    dX[k][2] += coeff * (S[6]*y[0] + S[7]*y[1] + S[8]*y[2]);
                }
            }

            for (f = 0; g_abl.enable_fov && f < 5; ++f) {
                double rhs_f = (f < 4) ? CCMPC_FOV_APEX_TOL : CCMPC_RANGE_MAX;
                double vf = fov_n_cur[k - 1][f][0] * (X[k][0] - X[k - 1][0])
                          + fov_n_cur[k - 1][f][1] * (X[k][1] - X[k - 1][1])
                          + fov_n_cur[k - 1][f][2] * (X[k][2] - X[k - 1][2])
                          - rhs_f;
                double vf_eff = vf + 0.016;
                if (vf_eff > 0.0) {
                    double gf, gf_pp;
                    J += c1_hinge_penalty(vf_eff, 122000.0, 0.017, 1.25e6, &gf, &gf_pp);
                    dX[k][0] += gf * fov_n_cur[k - 1][f][0];
                    dX[k][1] += gf * fov_n_cur[k - 1][f][1];
                    dX[k][2] += gf * fov_n_cur[k - 1][f][2];
                    dX[k - 1][0] -= gf * fov_n_cur[k - 1][f][0];
                    dX[k - 1][1] -= gf * fov_n_cur[k - 1][f][1];
                    dX[k - 1][2] -= gf * fov_n_cur[k - 1][f][2];
                }
            }
        }
    }

    for (j = 0; j < CCMPC_NX; ++j) lam[j] = dX[CCMPC_HORIZON][j];

    for (k = CCMPC_HORIZON - 1; k >= 0; --k) {
        double Ak[CCMPC_NX * CCMPC_NX], Bk[CCMPC_NX * CCMPC_NU];
        double lam_new[CCMPC_NX];
        for (j = 0; j < CCMPC_NU; ++j) {
            double uk = U[k][j];
            J += rc[j] * uk * uk;
            gU[k][j] = 2.0 * rc[j] * uk;
            if (k < CCMPC_HORIZON - 1) {
                double duk = U[k + 1][j] - uk;
                J += rdu[j] * duk * duk;
                gU[k][j] -= 2.0 * rdu[j] * duk;
            }
            if (k > 0) {
                double duk_p = uk - U[k - 1][j];
                gU[k][j] += 2.0 * rdu[j] * duk_p;
            }
        }
        quad_rk4_jacobian(X[k], U[k], CCMPC_MPC_DT, Ak, Bk);
        for (j = 0; j < CCMPC_NU; ++j) {
            double s_val = 0.0;
            for (i = 0; i < CCMPC_NX; ++i) s_val += Bk[i * CCMPC_NU + j] * lam[i];
            gU[k][j] += s_val;
        }
        for (j = 0; j < CCMPC_NX; ++j) {
            double s_val = dX[k][j];
            for (i = 0; i < CCMPC_NX; ++i) s_val += Ak[i * CCMPC_NX + j] * lam[i];
            lam_new[j] = s_val;
        }
        for (j = 0; j < CCMPC_NX; ++j) lam[j] = lam_new[j];
    }

    return J;
}

static double eval_full_kkt_obj_cell(
    double d,
    double pi,
    double dw,
    double sig_w
) {
    double sqrt2 = 1.41421356237309504880;
    double obj = 2.0 * d * d;
    double g_p = pi - d;
    double z_d, gw, dp, dpp;

    if (g_abl.enable_prob && g_p > 0.0) {
        obj += c1_hinge_penalty(g_p, 42000.0, 0.003, 4.5e5, &dp, &dpp);
    }
    z_d = sqrt2 * ccmpc_erfinv(1.0 - 2.0 * ccmpc_clamp(d, 1.0e-9, 0.499999));
    gw = 1.0 + z_d * sig_w - dw;
    if (g_abl.enable_dist && gw > 0.0) {
        obj += c1_hinge_penalty(gw, 1700.0, 0.02, 1100.0, &dp, &dpp);
    }
    return obj;
}

static void eval_full_kkt_grad_hess_z(
    double z_d,
    double pi,
    double dw,
    double sig_w,
    double *d_out,
    double *g_out,
    double *h_out,
    double *phi_out
) {
    double inv_sqrt2 = 0.70710678118654752440;
    double inv_sqrt2pi = 0.39894228040143267794;
    double d = 0.5 * fast_erfc(z_d * inv_sqrt2);
    double grad = 4.0 * d;
    double hess = 4.0;
    double g_p = pi - d;
    double gw = 1.0 + z_d * sig_w - dw;
    double phi_d = inv_sqrt2pi * exp(-0.5 * z_d * z_d);

    if (g_abl.enable_prob && g_p > 0.0) {
        double dp_p, dpp_p;
        c1_hinge_penalty(g_p, 42000.0, 0.003, 4.5e5, &dp_p, &dpp_p);
        grad -= dp_p;
        hess += dpp_p;
    }

    if (g_abl.enable_dist && gw > 0.0 && phi_d > 1.0e-12) {
        double dp_w, dpp_w;
        double inv_phi = 1.0 / phi_d;
        c1_hinge_penalty(gw, 1700.0, 0.02, 1100.0, &dp_w, &dpp_w);
        grad -= sig_w * dp_w * inv_phi;
        hess += sig_w * (sig_w * dpp_w + z_d * dp_w) * inv_phi * inv_phi;
    }
    if (d_out) *d_out = d;
    *g_out = grad;
    *h_out = hess;
    if (phi_out) *phi_out = phi_d;
}

static void eval_full_kkt_grad_hess_cell(
    double d,
    double pi,
    double dw,
    double sig_w,
    double *g_out,
    double *h_out,
    double *z_out
) {
    double sqrt2 = 1.41421356237309504880;
    double z_d = sqrt2 * ccmpc_erfinv(1.0 - 2.0 * ccmpc_clamp(d, 1.0e-9, 0.499999));
    eval_full_kkt_grad_hess_z(z_d, pi, dw, sig_w, NULL, g_out, h_out, NULL);
    if (z_out) *z_out = z_d;
}

static double solve_cell_delta_bisect_ref(
    double pi,
    double dw,
    double sig_w,
    double nu,
    double d_min,
    double d_max,
    double z_dmin
) {
    double lo = d_min, hi = d_max;
    double g_lo, h_lo, g_hi, h_hi;
    int it;

    if (pi <= d_min && (1.0 + z_dmin * sig_w - dw) <= 0.0) {
        return d_min;
    }

    eval_full_kkt_grad_hess_cell(d_min, pi, dw, sig_w, &g_lo, &h_lo, NULL);
    if (g_lo + nu >= 0.0) return d_min;

    eval_full_kkt_grad_hess_cell(d_max, pi, dw, sig_w, &g_hi, &h_hi, NULL);
    if (g_hi + nu <= 0.0) return d_max;

    for (it = 0; it < 42; ++it) {
        double mid = 0.5 * (lo + hi);
        double gm, hm;
        eval_full_kkt_grad_hess_cell(mid, pi, dw, sig_w, &gm, &hm, NULL);
        if (gm + nu > 0.0) {
            hi = mid;
        } else {
            lo = mid;
        }
        if (hi - lo <= 1.0e-13) break;
    }
    return 0.5 * (lo + hi);
}

static double solve_cell_delta_newton(
    double pi,
    double dw,
    double sig_w,
    double nu,
    double d_min,
    double d_max,
    double z_warm,
    double g_dmin,
    double g_dmax,
    double z_dmin,
    double z_dmax,
    double *h_at_sol,
    double *z_at_sol
) {
    /* Solve F(z) = g(delta(z)) + nu = 0 on z in [z_dmax, z_dmin], where F'(z) = -phi(z)*h < 0 */
    double lo_z = z_dmax, hi_z = z_dmin;
    double z, d, g, h, phi_d, f, tol_f;
    int it;

    if (g_dmin + nu >= 0.0) {
        if (h_at_sol) *h_at_sol = 0.0;
        if (z_at_sol) *z_at_sol = z_dmin;
        return d_min;
    }
    if (g_dmax + nu <= 0.0) {
        if (h_at_sol) *h_at_sol = 0.0;
        if (z_at_sol) *z_at_sol = z_dmax;
        return d_max;
    }

    if (z_warm > lo_z + 1.0e-9 && z_warm < hi_z - 1.0e-9) {
        z = z_warm;
    } else {
        double z_obs = (dw - 1.0) / sig_w;
        if (z_obs > lo_z + 1.0e-6 && z_obs < hi_z - 1.0e-6) {
            z = z_obs;
        } else {
            z = 0.5 * (lo_z + hi_z);
        }
    }

    tol_f = 1.0e-9 * (1.0 + fabs(nu));
    d = d_min; g = 0.0; h = 4.0; phi_d = 0.1;

    for (it = 0; it < 24; ++it) {
        double z_new, df_dz;
        eval_full_kkt_grad_hess_z(z, pi, dw, sig_w, &d, &g, &h, &phi_d);
        f = g + nu;
        if (fabs(f) <= tol_f || (hi_z - lo_z) <= 1.0e-11) {
            break;
        }
        /* F(z) is strictly decreasing in z: if F(z) > 0, root is at larger z (smaller delta) */
        if (f > 0.0) {
            lo_z = z;
        } else {
            hi_z = z;
        }
        df_dz = -phi_d * h;
        if (df_dz < -1.0e-14) {
            z_new = z - f / df_dz;
        } else {
            z_new = 0.5 * (lo_z + hi_z);
        }
        /* Safeguard: fall back to bisection if Newton step leaves strict bracket */
        if (!(z_new > lo_z && z_new < hi_z)) {
            z_new = 0.5 * (lo_z + hi_z);
        }
        z = z_new;
    }

    eval_full_kkt_grad_hess_z(z, pi, dw, sig_w, &d, &g, &h, &phi_d);
    if (h_at_sol) *h_at_sol = h;
    if (z_at_sol) *z_at_sol = z;
    return ccmpc_clamp(d, d_min, d_max);
}

static double compute_kkt_residual_arrays(
    const double *pi_arr,
    const double *dw_arr,
    const double *sw_arr,
    const double *d_arr,
    int n_act,
    double d_min,
    double d_max,
    double eps_cap,
    double nu
) {
    double max_res = 0.0;
    double sum_d = 0.0;
    double scale = 1.0 + fabs(nu);
    int i;

    for (i = 0; i < n_act; ++i) {
        double d = d_arr[i];
        double g, h, r, viol = 0.0;
        sum_d += d;
        eval_full_kkt_grad_hess_cell(d, pi_arr[i], dw_arr[i], sw_arr[i], &g, &h, NULL);
        r = g + nu;
        if (d <= d_min + 1.0e-10) {
            if (r < 0.0) viol = -r;
        } else if (d >= d_max - 1.0e-10) {
            if (r > 0.0) viol = r;
        } else {
            viol = fabs(r);
        }
        viol /= scale;
        if (viol > max_res) max_res = viol;
    }
    /* Dual complementary slackness and primal budget feasibility */
    if (nu > 1.0e-12 && sum_d < eps_cap) {
        double cs = (eps_cap - sum_d);
        if (cs > max_res) max_res = cs;
    }
    if (sum_d > eps_cap) {
        double pf = (sum_d - eps_cap);
        if (pf > max_res) max_res = pf;
    }
    return max_res;
}

static void solve_kkt_arrays_newton(
    const double *pi_arr,
    const double *dw_arr,
    const double *sw_arr,
    int n_act,
    double d_min,
    double d_max,
    double eps_cap,
    double *d_io,
    double *z_out,
    double *nu_io,
    double *kkt_res_out
) {
    double sqrt2 = 1.41421356237309504880;
    double z_dmin = sqrt2 * ccmpc_erfinv(1.0 - 2.0 * ccmpc_clamp(d_min, 1.0e-9, 0.499999));
    double z_dmax = sqrt2 * ccmpc_erfinv(1.0 - 2.0 * ccmpc_clamp(d_max, 1.0e-9, 0.499999));
    int cand_idx[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double g_min_c[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double g_max_c[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double d_cand[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double z_cand[CCMPC_HORIZON * CCMPC_K_SLOTS];
    int n_cand = 0;
    double base_sum = 0.0;
    double sum0 = 0.0, nu_lo = 0.0, nu_hi = 0.0, nu_use = 0.0;
    double nu_warm = (nu_io && *nu_io > 0.0) ? (*nu_io) : 0.0;
    int i, c, it;

    if (n_act <= 0) {
        if (nu_io) *nu_io = 0.0;
        if (kkt_res_out) *kkt_res_out = 0.0;
        return;
    }

    for (i = 0; i < n_act; ++i) {
        double pi = pi_arr[i];
        double dw = dw_arr[i];
        double sw = sw_arr[i];
        int prob_inactive = (!g_abl.enable_prob) || (pi <= d_min);
        int dist_inactive = (!g_abl.enable_dist) || ((1.0 + z_dmin * sw - dw) <= 0.0);
        if (prob_inactive && dist_inactive) {
            d_io[i] = d_min;
            if (z_out) z_out[i] = z_dmin;
            base_sum += d_min;
        } else {
            double gmin, hmin, gmax, hmax, d0, z0;
            eval_full_kkt_grad_hess_z(z_dmin, pi, dw, sw, NULL, &gmin, &hmin, NULL);
            if (gmin >= 0.0) {
                d_io[i] = d_min;
                if (z_out) z_out[i] = z_dmin;
                base_sum += d_min;
            } else {
                double z_w0 = (z_out && z_out[i] > z_dmax && z_out[i] < z_dmin) ? z_out[i] : 0.0;
                eval_full_kkt_grad_hess_z(z_dmax, pi, dw, sw, NULL, &gmax, &hmax, NULL);
                cand_idx[n_cand] = i;
                g_min_c[n_cand] = gmin;
                g_max_c[n_cand] = gmax;
                if (-gmin + 1.0 > nu_hi) nu_hi = -gmin + 1.0;
                d0 = solve_cell_delta_newton(pi, dw, sw, 0.0, d_min, d_max, z_w0,
                                             gmin, gmax, z_dmin, z_dmax, NULL, &z0);
                d_cand[n_cand] = d0;
                z_cand[n_cand] = z0;
                sum0 += d0;
                n_cand++;
            }
        }
    }
    sum0 += base_sum;

    if (sum0 <= eps_cap || n_cand == 0) {
        nu_use = 0.0;
        for (c = 0; c < n_cand; ++c) {
            int idx = cand_idx[c];
            d_io[idx] = d_cand[c];
            if (z_out) z_out[idx] = z_cand[c];
        }
    } else {
        double target_cand = eps_cap - base_sum;
        double nu;
        double z_warm_c[CCMPC_HORIZON * CCMPC_K_SLOTS];

        if (nu_warm > 0.0 && nu_warm < nu_hi) {
            nu = nu_warm;
        } else {
            /* Geometric initial guess avoids getting stuck in all-clamped high-nu plateau */
            nu = (nu_hi > 100.0) ? sqrt(nu_hi) : (0.25 * nu_hi);
        }

        for (c = 0; c < n_cand; ++c) {
            int idx = cand_idx[c];
            z_warm_c[c] = (z_out && z_out[idx] > z_dmax && z_out[idx] < z_dmin) ? z_out[idx] : z_cand[c];
        }

        for (it = 0; it < 48; ++it) {
            double s_c = 0.0;
            double ds_dnu = 0.0;
            double err, nu_new;

            for (c = 0; c < n_cand; ++c) {
                int idx = cand_idx[c];
                double h_sol = 0.0, z_sol = z_dmin;
                double dc = solve_cell_delta_newton(
                    pi_arr[idx], dw_arr[idx], sw_arr[idx], nu,
                    d_min, d_max, z_warm_c[c],
                    g_min_c[c], g_max_c[c], z_dmin, z_dmax,
                    &h_sol, &z_sol
                );
                d_cand[c] = dc;
                z_cand[c] = z_sol;
                z_warm_c[c] = z_sol;
                s_c += dc;
                if (h_sol > 1.0e-12) {
                    ds_dnu -= 1.0 / h_sol;
                }
            }

            err = s_c - target_cand;
            if (err > 0.0) {
                nu_lo = nu;
            } else {
                nu_hi = nu;
            }

            if ((err <= 0.0 && -err <= 1.0e-9) || (nu_hi - nu_lo) <= 1.0e-12 * (1.0 + nu_hi)) {
                nu_use = nu;
                break;
            }

            if (ds_dnu < -1.0e-14) {
                nu_new = nu - err / ds_dnu;
            } else if (nu_lo > 1.0 && nu_hi / nu_lo > 16.0) {
                nu_new = sqrt(nu_lo * nu_hi);
            } else {
                nu_new = 0.5 * (nu_lo + nu_hi);
            }
            if (!(nu_new > nu_lo && nu_new < nu_hi)) {
                if (nu_lo > 1.0 && nu_hi / nu_lo > 16.0) {
                    nu_new = sqrt(nu_lo * nu_hi);
                } else {
                    nu_new = 0.5 * (nu_lo + nu_hi);
                }
            }
            nu = nu_new;
            nu_use = nu;
        }

        /* Enforce strict primal feasibility sum(d) <= eps_cap only when bracket is tight */
        {
            double s_check = base_sum;
            for (c = 0; c < n_cand; ++c) s_check += d_cand[c];
            if (s_check > eps_cap && (nu_hi - nu_lo) <= 1.0e-6 * (1.0 + nu_hi)) {
                nu_use = nu_hi;
                for (c = 0; c < n_cand; ++c) {
                    int idx = cand_idx[c];
                    double z_sol = z_dmin;
                    d_cand[c] = solve_cell_delta_newton(
                        pi_arr[idx], dw_arr[idx], sw_arr[idx], nu_use,
                        d_min, d_max, z_warm_c[c],
                        g_min_c[c], g_max_c[c], z_dmin, z_dmax,
                        NULL, &z_sol
                    );
                    z_cand[c] = z_sol;
                }
            }
        }

        for (c = 0; c < n_cand; ++c) {
            int idx = cand_idx[c];
            d_io[idx] = d_cand[c];
            if (z_out) z_out[idx] = z_cand[c];
        }
    }

    if (nu_io) *nu_io = nu_use;
    if (kkt_res_out) {
        double max_res = 0.0, sum_d = base_sum, scale = 1.0 + fabs(nu_use);
        for (c = 0; c < n_cand; ++c) {
            int idx = cand_idx[c];
            double dc = d_cand[c], gc, hc, r, viol = 0.0;
            sum_d += dc;
            eval_full_kkt_grad_hess_z(z_cand[c], pi_arr[idx], dw_arr[idx], sw_arr[idx], NULL, &gc, &hc, NULL);
            r = gc + nu_use;
            if (dc <= d_min + 1.0e-10) {
                if (r < 0.0) viol = -r;
            } else if (dc >= d_max - 1.0e-10) {
                if (r > 0.0) viol = r;
            } else {
                viol = fabs(r);
            }
            viol /= scale;
            if (viol > max_res) max_res = viol;
        }
        if (nu_use > 1.0e-12 && sum_d < eps_cap && (eps_cap - sum_d) > max_res) {
            max_res = eps_cap - sum_d;
        }
        if (sum_d > eps_cap && (sum_d - eps_cap) > max_res) {
            max_res = sum_d - eps_cap;
        }
        *kkt_res_out = max_res;
    }
}

static void solve_kkt_arrays_bisect_ref(
    const double *pi_arr,
    const double *dw_arr,
    const double *sw_arr,
    int n_act,
    double d_min,
    double d_max,
    double eps_cap,
    double *d_out,
    double *nu_out,
    double *kkt_res_out
) {
    double sqrt2 = 1.41421356237309504880;
    double z_dmin = sqrt2 * ccmpc_erfinv(1.0 - 2.0 * ccmpc_clamp(d_min, 1.0e-9, 0.499999));
    double sum0 = 0.0, nu_lo = 0.0, nu_hi = 0.0, nu_use = 0.0;
    int i, bit;

    for (i = 0; i < n_act; ++i) {
        double g_min, h_min, d0;
        if (pi_arr[i] <= d_min && (1.0 + z_dmin * sw_arr[i] - dw_arr[i]) <= 0.0) {
            d0 = d_min;
        } else {
            eval_full_kkt_grad_hess_cell(d_min, pi_arr[i], dw_arr[i], sw_arr[i], &g_min, &h_min, NULL);
            if (-g_min + 1.0 > nu_hi) nu_hi = -g_min + 1.0;
            d0 = solve_cell_delta_bisect_ref(pi_arr[i], dw_arr[i], sw_arr[i], 0.0, d_min, d_max, z_dmin);
        }
        d_out[i] = d0;
        sum0 += d0;
    }

    if (sum0 > eps_cap) {
        for (bit = 0; bit < 48; ++bit) {
            double nu_m = 0.5 * (nu_lo + nu_hi);
            double s_m = 0.0;
            for (i = 0; i < n_act; ++i) {
                s_m += solve_cell_delta_bisect_ref(pi_arr[i], dw_arr[i], sw_arr[i], nu_m, d_min, d_max, z_dmin);
            }
            if (s_m > eps_cap) {
                nu_lo = nu_m;
            } else {
                nu_hi = nu_m;
                if (bit >= 20 && (eps_cap - s_m) <= 1.0e-10) break;
            }
        }
        nu_use = nu_hi;
        for (i = 0; i < n_act; ++i) {
            d_out[i] = solve_cell_delta_bisect_ref(pi_arr[i], dw_arr[i], sw_arr[i], nu_use, d_min, d_max, z_dmin);
        }
    }

    if (nu_out) *nu_out = nu_use;
    if (kkt_res_out) {
        *kkt_res_out = compute_kkt_residual_arrays(
            pi_arr, dw_arr, sw_arr, d_out, n_act, d_min, d_max, eps_cap, nu_use
        );
    }
}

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
) {
    double d_newt[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double d_bise[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double nu_n = 0.0, nu_b = 0.0, res_n = 0.0, res_b = 0.0;
    double obj_n = 0.0, obj_b = 0.0, max_diff = 0.0, sum_n = 0.0;
    double t0, t1, t2;
    int i, n = (n_act > CCMPC_HORIZON * CCMPC_K_SLOTS) ? (CCMPC_HORIZON * CCMPC_K_SLOTS) : n_act;

    if (n <= 0) return;
    for (i = 0; i < n; ++i) d_newt[i] = d_min;

    t0 = ccmpc_now_ms();
    solve_kkt_arrays_newton(pi_arr, dw_arr, sw_arr, n, d_min, d_max, eps_cap, d_newt, NULL, &nu_n, &res_n);
    t1 = ccmpc_now_ms();
    solve_kkt_arrays_bisect_ref(pi_arr, dw_arr, sw_arr, n, d_min, d_max, eps_cap, d_bise, &nu_b, &res_b);
    t2 = ccmpc_now_ms();

    for (i = 0; i < n; ++i) {
        double diff = fabs(d_newt[i] - d_bise[i]);
        if (diff > max_diff) max_diff = diff;
        sum_n += d_newt[i];
        obj_n += eval_full_kkt_obj_cell(d_newt[i], pi_arr[i], dw_arr[i], sw_arr[i]);
        obj_b += eval_full_kkt_obj_cell(d_bise[i], pi_arr[i], dw_arr[i], sw_arr[i]);
    }

    if (max_delta_diff_out) *max_delta_diff_out = max_diff;
    if (obj_gap_out) *obj_gap_out = fabs(obj_n - obj_b);
    if (kkt_res_newton_out) *kkt_res_newton_out = res_n;
    if (kkt_res_bisect_out) *kkt_res_bisect_out = res_b;
    if (primal_feas_newton_out) *primal_feas_newton_out = (sum_n > eps_cap) ? (sum_n - eps_cap) : 0.0;
    if (time_newton_us_out) *time_newton_us_out = (t1 - t0) * 1000.0;
    if (time_bisect_us_out) *time_bisect_us_out = (t2 - t1) * 1000.0;
}

static void solve_kkt_arrays_al_closedform(
    const double *pi_arr,
    const double *lam_arr,
    int n_act,
    double rho,
    double d_min,
    double d_max,
    double eps_cap,
    double *d_out,
    double *nu_io,
    double *kkt_res_out
) {
    /* Exact closed-form KKT for strictly convex AL subproblem:
       min_d sum_i [ 2*d_i^2 + (1/(2*rho))*(max(0, lam_i + rho*(p_i - d_i))^2 - lam_i^2) ]
       s.t. d_min <= d_i <= d_max, sum_i d_i <= eps_cap.
       Stationarity: d_i*(nu) = clamp((lam_i + rho*p_i - nu) / (4 + rho), d_min, d_max). */
    double denom = 4.0 + rho;
    double inv_denom = 1.0 / denom;
    double c_arr[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double sum0 = 0.0, nu_lo = 0.0, nu_hi = 0.0, nu_use = 0.0;
    double nu_warm = (nu_io && *nu_io > 0.0) ? (*nu_io) : 0.0;
    int i, it;

    if (n_act <= 0) {
        if (nu_io) *nu_io = 0.0;
        if (kkt_res_out) *kkt_res_out = 0.0;
        return;
    }

    for (i = 0; i < n_act; ++i) {
        double ci = lam_arr[i] + rho * pi_arr[i];
        double d0 = ccmpc_clamp(ci * inv_denom, d_min, d_max);
        double hi_cand = ci - denom * d_min;
        c_arr[i] = ci;
        d_out[i] = d0;
        sum0 += d0;
        if (hi_cand + 1.0 > nu_hi) nu_hi = hi_cand + 1.0;
    }

    if (sum0 <= eps_cap) {
        nu_use = 0.0;
    } else {
        double nu = (nu_warm > 0.0 && nu_warm < nu_hi) ? nu_warm : (0.5 * nu_hi);
        for (it = 0; it < 36; ++it) {
            double s_val = 0.0;
            int n_free = 0;
            double err, nu_new;
            for (i = 0; i < n_act; ++i) {
                double raw = (c_arr[i] - nu) * inv_denom;
                if (raw <= d_min) {
                    d_out[i] = d_min;
                } else if (raw >= d_max) {
                    d_out[i] = d_max;
                } else {
                    d_out[i] = raw;
                    n_free++;
                }
                s_val += d_out[i];
            }
            err = s_val - eps_cap;
            if (err > 0.0) nu_lo = nu;
            else nu_hi = nu;

            if ((err <= 0.0 && -err <= 1.0e-11) || (nu_hi - nu_lo) <= 1.0e-12 * (1.0 + nu_hi)) {
                nu_use = nu;
                break;
            }
            if (n_free > 0) {
                double ds_dnu = -((double)n_free) * inv_denom;
                nu_new = nu - err / ds_dnu;
            } else {
                nu_new = 0.5 * (nu_lo + nu_hi);
            }
            if (!(nu_new > nu_lo && nu_new < nu_hi)) {
                nu_new = 0.5 * (nu_lo + nu_hi);
            }
            nu = nu_new;
            nu_use = nu;
        }
        /* Strict primal feasibility guard */
        {
            double s_chk = 0.0;
            for (i = 0; i < n_act; ++i) s_chk += d_out[i];
            if (s_chk > eps_cap) {
                nu_use = nu_hi;
                for (i = 0; i < n_act; ++i) {
                    d_out[i] = ccmpc_clamp((c_arr[i] - nu_use) * inv_denom, d_min, d_max);
                }
            }
        }
    }

    if (nu_io) *nu_io = nu_use;
    if (kkt_res_out) {
        double max_res = 0.0, sum_d = 0.0, scale = 1.0 + fabs(nu_use);
        for (i = 0; i < n_act; ++i) {
            double d = d_out[i];
            double q = lam_arr[i] + rho * (pi_arr[i] - d);
            double q_pos = (q > 0.0) ? q : 0.0;
            double r = 4.0 * d - q_pos + nu_use;
            double viol = 0.0;
            sum_d += d;
            if (d <= d_min + 1.0e-12) {
                if (r < 0.0) viol = -r;
            } else if (d >= d_max - 1.0e-12) {
                if (r > 0.0) viol = r;
            } else {
                viol = fabs(r);
            }
            viol /= scale;
            if (viol > max_res) max_res = viol;
        }
        if (nu_use > 1.0e-12 && sum_d < eps_cap && (eps_cap - sum_d) > max_res) max_res = eps_cap - sum_d;
        if (sum_d > eps_cap && (sum_d - eps_cap) > max_res) max_res = sum_d - eps_cap;
        *kkt_res_out = max_res;
    }
}

static void solve_delta_kkt_exact(
    const double X[CCMPC_STEPS][CCMPC_NX],
    const CcmpcHorizonContext *hctx,
    const int act_k[CCMPC_HORIZON * CCMPC_K_SLOTS],
    const int act_s[CCMPC_HORIZON * CCMPC_K_SLOTS],
    int n_act,
    double d_min,
    double d_max,
    double eps_cap,
    double delta[CCMPC_HORIZON][CCMPC_K_SLOTS],
    double z_req_mat[CCMPC_HORIZON][CCMPC_K_SLOTS],
    double *nu_warm_io,
    double *kkt_res_out
) {
    double inv_sqrt2 = 0.70710678118654752440;
    double p_act[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double dw_act[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double sw_act[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double d_act[CCMPC_HORIZON * CCMPC_K_SLOTS];
    double z_act[CCMPC_HORIZON * CCMPC_K_SLOTS];
    int idx;

    if (n_act <= 0) {
        memset(delta, 0, sizeof(double) * CCMPC_HORIZON * CCMPC_K_SLOTS);
        if (z_req_mat) memset(z_req_mat, 0, sizeof(double) * CCMPC_HORIZON * CCMPC_K_SLOTS);
        if (nu_warm_io) *nu_warm_io = 0.0;
        if (kkt_res_out) *kkt_res_out = 0.0;
        return;
    }

    /* Extract primal warm-start from current delta before overwriting */
    for (idx = 0; idx < n_act; ++idx) {
        int ak = act_k[idx];
        int as = act_s[idx];
        double y_a[3], dw_a, sw_a, z_a, pi;
        compute_whitened_dist(X[ak + 1], hctx->slot_pred[as][ak + 1], hctx->slot_s_mat[as], y_a, &dw_a);
        sw_a = hctx->slot_sigma_w[ak + 1][as];
        z_a = (dw_a - 1.0) / sw_a;
        pi = (z_a <= 6.5) ? (0.5 * fast_erfc(z_a * inv_sqrt2)) : 0.0;
        p_act[idx] = pi;
        dw_act[idx] = dw_a;
        sw_act[idx] = sw_a;
        d_act[idx] = ccmpc_clamp(delta[ak][as], d_min, d_max);
        z_act[idx] = (z_req_mat) ? z_req_mat[ak][as] : 0.0;
    }

    if (g_abl.enable_al && !g_abl.enable_dist) {
        double lam_act[CCMPC_HORIZON * CCMPC_K_SLOTS];
        double sqrt2 = 1.41421356237309504880;
        for (idx = 0; idx < n_act; ++idx) {
            lam_act[idx] = g_abl.al_lambda[act_k[idx]][act_s[idx]];
        }
        solve_kkt_arrays_al_closedform(
            p_act, lam_act, n_act, g_abl.al_rho, d_min, d_max, eps_cap,
            d_act, nu_warm_io, kkt_res_out
        );
        if (z_req_mat) {
            for (idx = 0; idx < n_act; ++idx) {
                z_act[idx] = sqrt2 * ccmpc_erfinv(1.0 - 2.0 * ccmpc_clamp(d_act[idx], 1.0e-9, 0.499999));
            }
        }
    } else {
        solve_kkt_arrays_newton(
            p_act, dw_act, sw_act, n_act, d_min, d_max, eps_cap,
            d_act, z_req_mat ? z_act : NULL, nu_warm_io, kkt_res_out
        );
    }

    memset(delta, 0, sizeof(double) * CCMPC_HORIZON * CCMPC_K_SLOTS);
    if (z_req_mat) memset(z_req_mat, 0, sizeof(double) * CCMPC_HORIZON * CCMPC_K_SLOTS);
    for (idx = 0; idx < n_act; ++idx) {
        int ak = act_k[idx];
        int as = act_s[idx];
        delta[ak][as] = d_act[idx];
        if (z_req_mat) z_req_mat[ak][as] = z_act[idx];
    }
}

static void run_spg_opt(
    const double x_hat[CCMPC_NX],
    double U[CCMPC_HORIZON][CCMPC_NU],
    double X[CCMPC_STEPS][CCMPC_NX],
    double delta[CCMPC_HORIZON][CCMPC_K_SLOTS],
    const double pg[3],
    const CcmpcHorizonContext *hctx,
    double z_req_mat[CCMPC_HORIZON][CCMPC_K_SLOTS],
    const double q_tgt_seq[CCMPC_STEPS][4],
    const int slot_is_dyn[CCMPC_K_SLOTS],
    const int act_k[CCMPC_HORIZON * CCMPC_K_SLOTS],
    const int act_s[CCMPC_HORIZON * CCMPC_K_SLOTS],
    int n_act,
    int risk_mode,
    int min_iters,
    int hard_iters,
    double d_min,
    double d_max,
    double eps_cap,
    double *nu_warm_io,
    double *kkt_res_out
) {
    double Uc[CCMPC_HORIZON][CCMPC_NU];
    double Xc[CCMPC_STEPS][CCMPC_NX];
    double gU[CCMPC_HORIZON][CCMPC_NU];
    double gdelta[CCMPC_HORIZON][CCMPC_K_SLOTS];
    double hdelta[CCMPC_HORIZON][CCMPC_K_SLOTS];
    double U_prev_it[CCMPC_HORIZON][CCMPC_NU];
    double gU_prev_it[CCMPC_HORIZON][CCMPC_NU];
    double fov_n_cur[CCMPC_HORIZON][5][3];
    double D_sc[CCMPC_NU] = {5.0e-3, 1.5e-6, 1.5e-6, 3.0e-7};
    double step_lim[CCMPC_NU] = {0.05, 0.0012, 0.0012, 0.0003};
    double alphas[9] = {1.0, 0.4, 0.16, 0.06, 0.02, 0.006, 0.0015, 0.0003, 0.00005};
    double u_lb[CCMPC_NU] = {CCMPC_U_LB_0, CCMPC_U_LB_RP, CCMPC_U_LB_RP, CCMPC_U_LB_YAW};
    double u_ub[CCMPC_NU] = {CCMPC_U_UB_0, CCMPC_U_UB_RP, CCMPC_U_UB_RP, CCMPC_U_UB_YAW};
    int has_prev_it = 0;
    double prev_alpha = 1.0;
    int k, j, it, ai;
    int max_it = hard_iters;

    build_traj_fov_normals(X, fov_n_cur);
    if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && n_act > 0) {
        solve_delta_kkt_exact(X, hctx, act_k, act_s, n_act, d_min, d_max, eps_cap, delta, z_req_mat, nu_warm_io, kkt_res_out);
    }

    for (it = 0; it < max_it; ++it) {
        double c0, gamma_U = 1.0;
        double chan_sc[CCMPC_NU];
        int imp = 0;

        if (it >= min_iters) {
            double sr_tol = 0.015 * CCMPC_EPS_REL;
            double fv_tol = 0.012;
            double sr = compute_traj_sum_risk(X, hctx);
            double fv = g_abl.enable_fov ? compute_fov_max_viol(X, hctx) : 0.0;
            if (sr <= sr_tol && fv <= fv_tol) break;
        }

        c0 = adj_grad(X, U, delta, pg, hctx, z_req_mat, q_tgt_seq, fov_n_cur, slot_is_dyn, risk_mode, gU, gdelta, hdelta);

        if (has_prev_it) {
            double sDs = 0.0, sy = 0.0, yDy = 0.0;
            for (k = 0; k < CCMPC_HORIZON; ++k) {
                for (j = 0; j < CCMPC_NU; ++j) {
                    double su = U[k][j] - U_prev_it[k][j];
                    double yu = gU[k][j] - gU_prev_it[k][j];
                    sDs += (su * su) / D_sc[j];
                    sy  += su * yu;
                    yDy += D_sc[j] * yu * yu;
                }
            }
            if (sy > 1.0e-16 && sDs > 1.0e-20 && yDy > 1.0e-20) {
                gamma_U = ((it % 2) == 1) ? (sy / yDy) : (sDs / sy);
                gamma_U = ccmpc_clamp(gamma_U, 0.06, 8.0);
            }
            if (prev_alpha < 0.20) {
                gamma_U *= 0.5;
            }
        }

        for (j = 0; j < CCMPC_NU; ++j) {
            double max_r = 1.0;
            for (k = 0; k < CCMPC_HORIZON; ++k) {
                double r = (gamma_U * D_sc[j] * fabs(gU[k][j])) / step_lim[j];
                if (r > max_r) max_r = r;
            }
            chan_sc[j] = (gamma_U * D_sc[j]) / max_r;
        }

        for (ai = 0; ai < 9; ++ai) {
            double alpha = alphas[ai];
            double gd_dot = 0.0, c_new;
            for (k = 0; k < CCMPC_HORIZON; ++k) {
                for (j = 0; j < CCMPC_NU; ++j) {
                    double u_cand = ccmpc_clamp(U[k][j] - alpha * chan_sc[j] * gU[k][j], u_lb[j], u_ub[j]);
                    double du = u_cand - U[k][j];
                    Uc[k][j] = u_cand;
                    gd_dot += gU[k][j] * du;
                }
            }

            if (gd_dot >= -1.0e-15) {
                break;
            }

            roll_trajectory(x_hat, Uc, CCMPC_MPC_DT, Xc);
            c_new = cost_only(Xc, Uc, delta, pg, hctx, z_req_mat, q_tgt_seq, fov_n_cur, slot_is_dyn, risk_mode);
            if (c_new <= c0 + 1.0e-4 * gd_dot) {
                memcpy(U_prev_it, U, sizeof(U_prev_it));
                memcpy(gU_prev_it, gU, sizeof(gU_prev_it));
                has_prev_it = 1;
                prev_alpha = alpha;
                memcpy(U, Uc, sizeof(Uc));
                memcpy(X, Xc, sizeof(Xc));
                imp = 1;
                break;
            }
        }

        if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && n_act > 0 && imp && (((it + 1) % 3) == 0)) {
            solve_delta_kkt_exact(X, hctx, act_k, act_s, n_act, d_min, d_max, eps_cap, delta, z_req_mat, nu_warm_io, kkt_res_out);
        }

        if (!imp) {
            if (has_prev_it) {
                has_prev_it = 0;
                prev_alpha = 1.0;
                continue;
            }
            break;
        }
        if (it == max_it - 1 && max_it < hard_iters + 24 && compute_traj_sum_risk(X, hctx) > 0.095 * CCMPC_EPS_REL) {
            max_it += 8;
        }
    }

    if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && n_act > 0) {
        solve_delta_kkt_exact(X, hctx, act_k, act_s, n_act, d_min, d_max, eps_cap, delta, z_req_mat, nu_warm_io, kkt_res_out);
    }
}

void joint_nmpc_init(CcmpcNmpcState *st) {
    int s;
    memset(st, 0, sizeof(*st));
    for (s = 0; s < CCMPC_K_SLOTS; ++s) st->prev_slot_ids[s] = -1;
    st->enable_apf = 1;
    st->enable_homotopy = 1;
    st->enable_fov = 1;
    st->enable_prob_penalty = 1;
    st->enable_dist_penalty = 1;
    st->core_weight_override = -1.0;
}

static double filter_cell_cap(const CcmpcNmpcState *st, int n_act, double d_max, double eps_cap);
static void record_plan_tests(CcmpcNmpcState *st, const CcmpcHorizonContext *hctx,
                              const double X[CCMPC_STEPS][CCMPC_NX], int n_act, double d_min, double eps_cap);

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
) {
    double t_start = ccmpc_now_ms();
    double pg[3], qg[4], pg_full[3], yaw_g, yaw_step1 = 0.0;
    double q_tgt_seq[CCMPC_STEPS][4];
    double U_init[CCMPC_HORIZON][CCMPC_NU];
    double U_hom[CCMPC_HORIZON][CCMPC_NU];
    double U[CCMPC_HORIZON][CCMPC_NU];
    double X[CCMPC_STEPS][CCMPC_NX], X_cand[CCMPC_STEPS][CCMPC_NX];
    double delta_alloc[CCMPC_HORIZON][CCMPC_K_SLOTS];
    double z_req_uni[CCMPC_HORIZON][CCMPC_K_SLOTS];
    double min_dw_s[CCMPC_K_SLOTS];
    int c_node_s[CCMPC_K_SLOTS];
    double best_cost, cand_cost, best_fov_viol, cand_fov_viol;
    double b_used = 0.0, sum_req = 0.0, fov_viol_max = 0.0;
    double inv_sqrt2 = 0.70710678118654752440;
    double sqrt2 = 1.41421356237309504880;
    double d_min, d_max, eps_cap;
    int act_k[CCMPC_HORIZON * CCMPC_K_SLOTS];
    int act_s[CCMPC_HORIZON * CCMPC_K_SLOTS];
    int slot_is_dyn[CCMPC_K_SLOTS];
    int n_act;
    double rho_sc = (st->rho_scale > 0.0) ? st->rho_scale : 1.0;
    int risk_mode = (st->risk_mode == CCMPC_RISK_MODE_UNIFORM)
        ? CCMPC_RISK_MODE_UNIFORM
        : ((st->risk_mode == CCMPC_RISK_MODE_IRA || st->risk_mode == CCMPC_RISK_MODE_SUM) ? st->risk_mode : CCMPC_RISK_MODE_OPTIMIZED);
    int k, s, j;

    sync_ablation_from_state(st);
    pg_full[0] = goal_state[0]; pg_full[1] = goal_state[1]; pg_full[2] = goal_state[2];
    qg[0] = goal_state[3]; qg[1] = goal_state[4]; qg[2] = goal_state[5]; qg[3] = goal_state[6];
    yaw_g = atan2(2.0*(qg[0]*qg[3] + qg[1]*qg[2]), 1.0 - 2.0*(qg[2]*qg[2] + qg[3]*qg[3]));

    /* 1. DP+APF warm-start generator + per-stage precomputed lookahead yaw target */
    guidance_warmstart_generator(st, goal_state, hctx, x_hat, pg, U_init);
    compute_q_tgt_seq(st, hctx, pg, pg_full, qg, yaw_g, q_tgt_seq, &yaw_step1);
    st->prev_target_yaw = yaw_step1;
    st->has_target_yaw = 1;

    /* Pure shifted U_prev without blending against U_init */
    if (st->has_u_prev) {
        for (k = 0; k < CCMPC_HORIZON; ++k) {
            int src_k = (k + 1 < CCMPC_HORIZON) ? (k + 1) : (CCMPC_HORIZON - 1);
            for (j = 0; j < CCMPC_NU; ++j) {
                U[k][j] = st->U_prev[src_k][j];
            }
        }
    } else {
        double X_tmp[CCMPC_STEPS][CCMPC_NX];
        roll_trajectory(x_hat, U_init, CCMPC_MPC_DT, X_tmp);
        if (compute_fov_max_viol(X_tmp, hctx) <= 0.030 || compute_traj_sum_risk(X_tmp, hctx) <= 0.10) {
            memcpy(U, U_init, sizeof(U));
        } else {
            double U_pd[CCMPC_HORIZON][CCMPC_NU];
            build_t0_pd_controls(x_hat, goal_state, U_pd, X_tmp);
            if (compute_traj_sum_risk(X_tmp, hctx) < 0.25) {
                memcpy(U, U_pd, sizeof(U));
            } else {
                memcpy(U, U_init, sizeof(U));
            }
        }
    }

    /* 2. Init Risk Allocation Matrix + Candidate Seed & FOV-Gated Homotopy */
    for (s = 0; s < CCMPC_K_SLOTS; ++s) {
        int is_d = 0;
        if (hctx->slot_active[s]) {
            double vs = ccmpc_norm3(hctx->slot_vel[s]);
            int tid = hctx->slot_track_id[s];
            if (tid >= 1 && tid <= CCMPC_MAX_TRACKS) {
                if (vs > CCMPC_DYN_SPEED_THR) st->track_dyn[tid - 1] = 1;
                is_d = (int)st->track_dyn[tid - 1];
            } else if (vs > CCMPC_DYN_SPEED_THR) {
                is_d = 1;
            }
        }
        slot_is_dyn[s] = is_d;
    }
    n_act = build_active_cell_list(hctx, act_k, act_s);
    get_delta_bounds(n_act, &d_min, &d_max, &eps_cap);
    if ((risk_mode == CCMPC_RISK_MODE_OPTIMIZED || risk_mode == CCMPC_RISK_MODE_SUM) && st->delta_max_override > 0.0) {
        d_max = ccmpc_clamp(st->delta_max_override, d_min, eps_cap < 0.49 ? eps_cap : 0.49);
    }
    init_risk_matrix(st, hctx, act_k, act_s, n_act, delta_alloc);
    g_abl.sum_rho = 0.0;
    g_abl.sum_lambda = 0.0;
    if (risk_mode == CCMPC_RISK_MODE_SUM) {
        /* delta is not a variable here: it only holds the cap p_i <= d_max of every pair */
        for (k = 0; k < n_act; ++k) delta_alloc[act_k[k]][act_s[k]] = d_max;
        if (n_act > 0) {
            g_abl.sum_rho = g_abl.al_rho / (double)n_act;
            g_abl.sum_lambda = 0.5 * st->al_lambda_sum;
        }
    }
    compute_z_req_matrix(hctx, delta_alloc, z_req_uni);

    {
        double fov_n_tmp[CCMPC_HORIZON][5][3];
        roll_trajectory(x_hat, U, CCMPC_MPC_DT, X);
        if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && n_act > 0) {
            solve_delta_kkt_exact(X, hctx, act_k, act_s, n_act, d_min, d_max, eps_cap, delta_alloc, z_req_uni, &st->last_kkt_nu, &st->last_kkt_residual);
        }
        build_traj_fov_normals(X, fov_n_tmp);
        best_cost = cost_only(X, U, delta_alloc, pg, hctx, z_req_uni, q_tgt_seq, fov_n_tmp, slot_is_dyn, risk_mode);
        best_fov_viol = g_abl.enable_fov ? compute_fov_max_viol(X, hctx) : 0.0;
    }

    if (st->has_u_prev) {
        double best_sr = compute_traj_sum_risk(X, hctx);
        double cand_delta[CCMPC_HORIZON][CCMPC_K_SLOTS];
        double cand_zreq[CCMPC_HORIZON][CCMPC_K_SLOTS];
        double cand_fov_n[CCMPC_HORIZON][5][3];
        double cand_nu = st->last_kkt_nu;
        roll_trajectory(x_hat, U_init, CCMPC_MPC_DT, X_cand);
        build_traj_fov_normals(X_cand, cand_fov_n);
        if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && n_act > 0) {
            memcpy(cand_delta, delta_alloc, sizeof(cand_delta));
            solve_delta_kkt_exact(X_cand, hctx, act_k, act_s, n_act, d_min, d_max, eps_cap, cand_delta, cand_zreq, &cand_nu, NULL);
            cand_cost = cost_only(X_cand, U_init, cand_delta, pg, hctx, cand_zreq, q_tgt_seq, cand_fov_n, slot_is_dyn, risk_mode);
        } else {
            cand_cost = cost_only(X_cand, U_init, delta_alloc, pg, hctx, z_req_uni, q_tgt_seq, cand_fov_n, slot_is_dyn, risk_mode);
        }
        cand_fov_viol = g_abl.enable_fov ? compute_fov_max_viol(X_cand, hctx) : 0.0;
        if (((best_sr > 0.08 * CCMPC_EPS_REL || best_fov_viol > 0.020) && cand_cost < best_cost && cand_fov_viol <= best_fov_viol) ||
            (cand_cost < best_cost && (cand_fov_viol <= 0.008 || cand_fov_viol < best_fov_viol))) {
            best_cost = cand_cost;
            best_fov_viol = cand_fov_viol;
            memcpy(U, U_init, sizeof(U));
            memcpy(X, X_cand, sizeof(X));
            if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && n_act > 0) {
                memcpy(delta_alloc, cand_delta, sizeof(delta_alloc));
                memcpy(z_req_uni, cand_zreq, sizeof(z_req_uni));
                st->last_kkt_nu = cand_nu;
            }
        }
    }

    /* Evaluate Left/Right/Over homotopy branches only if unsafe or high FOV violation */
    {
        double best_obs_viol = 0.0;
        double best_sr_h = compute_traj_sum_risk(X, hctx);
        int do_hom = 0;
        for (k = 1; k < CCMPC_STEPS; ++k) {
            for (s = 0; s < CCMPC_K_SLOTS; ++s) {
                double y[3], dw, vv;
                if (!hctx->slot_active[s]) continue;
                compute_whitened_dist(X[k], hctx->slot_pred[s][k], hctx->slot_s_mat[s], y, &dw);
                vv = 1.05 - dw;
                if (vv > best_obs_viol) best_obs_viol = vv;
            }
        }
        do_hom = g_abl.enable_homotopy && (best_obs_viol > 0.05 || best_sr_h > 0.08 * CCMPC_EPS_REL || (g_abl.enable_fov && best_fov_viol > 0.03));
        if (do_hom) {
            double fwd[2], fn, ux, uy;
            double offs[3][3];
            int b_idx;
            fwd[0] = pg_full[0] - x_hat[0];
            fwd[1] = pg_full[1] - x_hat[1];
            fn = sqrt(fwd[0]*fwd[0] + fwd[1]*fwd[1]);
            if (fn > 1.0e-4) { ux = fwd[0] / fn; uy = fwd[1] / fn; }
            else { ux = 0.0; uy = 1.0; }
            offs[0][0] = -0.85 * uy; offs[0][1] =  0.85 * ux; offs[0][2] = 0.0;
            offs[1][0] =  0.85 * uy; offs[1][1] = -0.85 * ux; offs[1][2] = 0.0;
            offs[2][0] =  0.0;       offs[2][1] =  0.0;       offs[2][2] = 0.75;
            for (b_idx = 0; b_idx < 3; ++b_idx) {
                double cand_obs_viol = 0.0;
                double cand_sr_h;
                int fov_ok, better_obs, better_fov;
                roll_homotopy_branch(x_hat, pg, pg_full, qg, offs[b_idx], U_hom);
                roll_trajectory(x_hat, U_hom, CCMPC_MPC_DT, X_cand);
                for (k = 1; k < CCMPC_STEPS; ++k) {
                    for (s = 0; s < CCMPC_K_SLOTS; ++s) {
                        double y[3], dw, vv;
                        if (!hctx->slot_active[s]) continue;
                        compute_whitened_dist(X_cand[k], hctx->slot_pred[s][k], hctx->slot_s_mat[s], y, &dw);
                        vv = 1.05 - dw;
                        if (vv > cand_obs_viol) cand_obs_viol = vv;
                    }
                }
                cand_sr_h = compute_traj_sum_risk(X_cand, hctx);
                if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && n_act > 0) {
                    double h_delta[CCMPC_HORIZON][CCMPC_K_SLOTS];
                    double h_zreq[CCMPC_HORIZON][CCMPC_K_SLOTS];
                    double h_fov_n[CCMPC_HORIZON][5][3];
                    double h_nu = st->last_kkt_nu;
                    build_traj_fov_normals(X_cand, h_fov_n);
                    memcpy(h_delta, delta_alloc, sizeof(h_delta));
                    solve_delta_kkt_exact(X_cand, hctx, act_k, act_s, n_act, d_min, d_max, eps_cap, h_delta, h_zreq, &h_nu, NULL);
                    cand_cost = cost_only(X_cand, U_hom, h_delta, pg, hctx, h_zreq, q_tgt_seq, h_fov_n, slot_is_dyn, risk_mode);
                    cand_fov_viol = g_abl.enable_fov ? compute_fov_max_viol(X_cand, hctx) : 0.0;
                    fov_ok = (cand_fov_viol <= 0.008 || cand_fov_viol <= best_fov_viol + 0.001);
                    better_obs = (cand_obs_viol < best_obs_viol - 0.05 && cand_cost < best_cost);
                    better_fov = (best_fov_viol > 0.02 && cand_fov_viol < best_fov_viol - 0.02 && cand_obs_viol <= best_obs_viol + 0.02);
                    if (fov_ok && (better_obs || better_fov)) {
                        best_cost = cand_cost;
                        best_obs_viol = cand_obs_viol;
                        best_sr_h = cand_sr_h;
                        best_fov_viol = cand_fov_viol;
                        memcpy(U, U_hom, sizeof(U));
                        memcpy(X, X_cand, sizeof(X));
                        memcpy(delta_alloc, h_delta, sizeof(delta_alloc));
                        memcpy(z_req_uni, h_zreq, sizeof(z_req_uni));
                    }
                } else {
                    double h_fov_n[CCMPC_HORIZON][5][3];
                    build_traj_fov_normals(X_cand, h_fov_n);
                    cand_cost = cost_only(X_cand, U_hom, delta_alloc, pg, hctx, z_req_uni, q_tgt_seq, h_fov_n, slot_is_dyn, risk_mode);
                    cand_fov_viol = g_abl.enable_fov ? compute_fov_max_viol(X_cand, hctx) : 0.0;
                    fov_ok = (cand_fov_viol <= 0.008 || cand_fov_viol <= best_fov_viol + 0.001);
                    better_obs = (cand_obs_viol < best_obs_viol - 0.05 && cand_cost < best_cost);
                    better_fov = (best_fov_viol > 0.02 && cand_fov_viol < best_fov_viol - 0.02 && cand_obs_viol <= best_obs_viol + 0.02);
                    if (fov_ok && (better_obs || better_fov)) {
                        best_cost = cand_cost;
                        best_obs_viol = cand_obs_viol;
                        best_sr_h = cand_sr_h;
                        best_fov_viol = cand_fov_viol;
                        memcpy(U, U_hom, sizeof(U));
                        memcpy(X, X_cand, sizeof(X));
                    }
                }
            }
        }
    }

    /* 3. Simultaneous (U, delta) SPG Optimization (OPTIMIZED), Outer-Loop IRA, or Fixed-Delta (UNIFORM) */
    {
        int min_i = 26;
        int hard_i = st->has_u_prev ? 64 : 80;
        if (risk_mode == CCMPC_RISK_MODE_IRA) {
            int ira_it, idx_a, n_tight;
            double surplus, add_each, sum_d;
            int is_tight[CCMPC_HORIZON * CCMPC_K_SLOTS];
            for (ira_it = 0; ira_it < 3; ++ira_it) {
                run_spg_opt(
                    x_hat, U, X, delta_alloc, pg, hctx, z_req_uni, q_tgt_seq, slot_is_dyn,
                    act_k, act_s, n_act, CCMPC_RISK_MODE_UNIFORM, min_i, hard_i, d_min, d_max, eps_cap,
                    NULL, NULL
                );
                if (ira_it == 2 || n_act <= 0) break;
                sum_d = 0.0;
                n_tight = 0;
                for (idx_a = 0; idx_a < n_act; ++idx_a) {
                    int ak = act_k[idx_a];
                    int as = act_s[idx_a];
                    double y_a[3], dw_a, z_a, pi, dk;
                    compute_whitened_dist(X[ak + 1], hctx->slot_pred[as][ak + 1], hctx->slot_s_mat[as], y_a, &dw_a);
                    z_a = (dw_a - 1.0) / hctx->slot_sigma_w[ak + 1][as];
                    pi = (z_a <= 6.5) ? (0.5 * fast_erfc(z_a * inv_sqrt2)) : 0.0;
                    dk = delta_alloc[ak][as];
                    if (pi >= 0.85 * dk && dk < d_max - 1.0e-9) {
                        is_tight[idx_a] = 1;
                        n_tight++;
                    } else {
                        is_tight[idx_a] = 0;
                        dk = ccmpc_clamp(0.7 * dk + 0.3 * pi, d_min, d_max);
                        delta_alloc[ak][as] = dk;
                    }
                    sum_d += delta_alloc[ak][as];
                }
                surplus = eps_cap - sum_d;
                if (n_tight <= 0 || surplus <= 1.0e-6) break;
                add_each = surplus / (double)n_tight;
                for (idx_a = 0; idx_a < n_act; ++idx_a) {
                    if (is_tight[idx_a]) {
                        int ak = act_k[idx_a];
                        int as = act_s[idx_a];
                        delta_alloc[ak][as] = ccmpc_clamp(delta_alloc[ak][as] + add_each, d_min, d_max);
                    }
                }
                compute_z_req_matrix(hctx, delta_alloc, z_req_uni);
            }
        } else if (st->enable_al) {
            /* Outer Augmented Lagrangian loop (up to 3 outer updates, warm-started dual lambda) */
            int al_it, idx_a, ps;
            double prev_max_cv = 1.0e9;
            /* Shift warm-start dual multipliers by track_id and step k+1 with gentle decay */
            memset(g_abl.al_lambda, 0, sizeof(g_abl.al_lambda));
            if (st->has_al_lambda) {
                for (s = 0; s < CCMPC_K_SLOTS; ++s) {
                    int tid = hctx->slot_track_id[s];
                    int match_ps = -1;
                    if (!hctx->slot_active[s] || tid < 0) continue;
                    for (ps = 0; ps < CCMPC_K_SLOTS; ++ps) {
                        if (st->prev_slot_ids[ps] == tid) { match_ps = ps; break; }
                    }
                    if (match_ps >= 0) {
                        for (k = 0; k < CCMPC_HORIZON; ++k) {
                            int src_k = (k + 1 < CCMPC_HORIZON) ? (k + 1) : (CCMPC_HORIZON - 1);
                            g_abl.al_lambda[k][s] = 0.5 * st->al_lambda[src_k][match_ps];
                        }
                    }
                }
            }
            g_abl.al_rho = 4.0e5 * rho_sc;

            for (al_it = 0; al_it < 3; ++al_it) {
                int loc_min = (al_it == 0) ? 16 : 6;
                int loc_max = (al_it == 0) ? 34 : 20;
                double max_cv_al = 0.0, sum_p_al = 0.0;
                if (risk_mode == CCMPC_RISK_MODE_SUM && n_act > 0) g_abl.sum_rho = g_abl.al_rho / (double)n_act;
                run_spg_opt(
                    x_hat, U, X, delta_alloc, pg, hctx, z_req_uni, q_tgt_seq, slot_is_dyn,
                    act_k, act_s, n_act, risk_mode, loc_min, loc_max, d_min, d_max, eps_cap,
                    &st->last_kkt_nu, &st->last_kkt_residual
                );
                for (idx_a = 0; idx_a < n_act; ++idx_a) {
                    int ak = act_k[idx_a], as = act_s[idx_a];
                    double y_a[3], dw_a, sw_a, p_a, cv_a, lam_new;
                    compute_whitened_dist(X[ak + 1], hctx->slot_pred[as][ak + 1], hctx->slot_s_mat[as], y_a, &dw_a);
                    sw_a = hctx->slot_sigma_w[ak + 1][as];
                    p_a = 0.5 * fast_erfc(((dw_a - 1.0) / sw_a) * inv_sqrt2);
                    sum_p_al += p_a;
                    cv_a = p_a - delta_alloc[ak][as];
                    if (cv_a > max_cv_al) max_cv_al = cv_a;
                    lam_new = g_abl.al_lambda[ak][as] + g_abl.al_rho * cv_a;
                    g_abl.al_lambda[ak][as] = ccmpc_clamp(lam_new, 0.0, 2.0e6);
                }
                if (risk_mode == CCMPC_RISK_MODE_SUM && n_act > 0) {
                    double g_sum = sum_p_al - CCMPC_TOTAL_EPS;
                    g_abl.sum_lambda = ccmpc_clamp(g_abl.sum_lambda + g_abl.sum_rho * g_sum, 0.0, 2.0e6);
                    if (g_sum / (double)n_act > max_cv_al) max_cv_al = g_sum / (double)n_act;
                }
                if (max_cv_al <= 1.0e-4 && sum_p_al <= CCMPC_TOTAL_EPS + 1.0e-4) {
                    break;
                }
                if (max_cv_al > 0.75 * prev_max_cv) {
                    g_abl.al_rho *= 3.0;
                    if (g_abl.al_rho > 4.0e6 * rho_sc) g_abl.al_rho = 4.0e6 * rho_sc;
                }
                prev_max_cv = max_cv_al;
            }
            memcpy(st->al_lambda, g_abl.al_lambda, sizeof(st->al_lambda));
            st->al_rho = g_abl.al_rho;
            st->has_al_lambda = 1;
            st->al_lambda_sum = g_abl.sum_lambda;
        } else {
            run_spg_opt(
                x_hat, U, X, delta_alloc, pg, hctx, z_req_uni, q_tgt_seq, slot_is_dyn,
                act_k, act_s, n_act, risk_mode, min_i, hard_i, d_min, d_max, eps_cap,
                &st->last_kkt_nu, &st->last_kkt_residual
            );
        }
    }

    /* 4. Evaluate Boole budget, actual joint risk, FOV violations & per-slot critical output */
    for (s = 0; s < CCMPC_K_SLOTS; ++s) {
        min_dw_s[s] = 1.0e9;
        c_node_s[s] = 0;
        st->prev_slot_ids[s] = hctx->slot_track_id[s];
    }
    fov_viol_max = compute_fov_max_viol(X, hctx);
    {
        double max_cv_step = 0.0;
        for (k = 0; k < CCMPC_HORIZON; ++k) {
            for (s = 0; s < CCMPC_K_SLOTS; ++s) {
                double dk = delta_alloc[k][s];
                if (!hctx->slot_active[s] || hctx->slot_sigma_w[k + 1][s] <= 1.0e-12) continue;
                b_used += dk;
                {
                    double y[3], dw, sw, p_ks, cv_ks;
                    compute_whitened_dist(X[k + 1], hctx->slot_pred[s][k + 1], hctx->slot_s_mat[s], y, &dw);
                    sw = hctx->slot_sigma_w[k + 1][s];
                    p_ks = 0.5 * ccmpc_erfc(((dw - 1.0) / sw) * inv_sqrt2);
                    sum_req += p_ks;
                    cv_ks = p_ks - dk;
                    if (cv_ks > max_cv_step) max_cv_step = cv_ks;
                    if (dw < min_dw_s[s]) { min_dw_s[s] = dw; c_node_s[s] = k; }
                }
            }
        }
        st->last_max_indiv_cc_res = max_cv_step;
        st->last_agg_risk_viol = (sum_req > CCMPC_TOTAL_EPS) ? (sum_req - CCMPC_TOTAL_EPS) : 0.0;
        st->last_budget_viol = (b_used > CCMPC_TOTAL_EPS) ? (b_used - CCMPC_TOTAL_EPS) : 0.0;
        st->last_fallback_active = 0;
        st->diag_pre_gate_cv = max_cv_step;
        st->diag_pre_gate_sump = sum_req;
        st->diag_post_smc_cv = max_cv_step;
        st->diag_post_smc_sump = sum_req;
        st->diag_post_fb_cv = 0.0;
        st->diag_final_cv = max_cv_step;
        st->diag_final_sump = sum_req;
        st->diag_gate_action = 0;
    }

    for (s = 0; s < CCMPC_K_SLOTS; ++s) {
        if (!hctx->slot_active[s]) {
            delta_crit_out[s] = 0.0;
            sigma_w_crit_out[s] = 0.0;
            r_safe_crit_out[s] = 1.0;
        } else {
            int kc = c_node_s[s];
            double dk = delta_alloc[kc][s];
            double sw = hctx->slot_sigma_w[kc + 1][s];
            double z_k = (sw > 1.0e-12 && dk > 0.0)
                ? (sqrt2 * ccmpc_erfinv(1.0 - 2.0 * ccmpc_clamp(dk, 1.0e-9, 0.499999)))
                : 0.0;
            delta_crit_out[s] = dk;
            sigma_w_crit_out[s] = sw;
            r_safe_crit_out[s] = 1.0 + z_k * sw;
        }
    }

    if (risk_mode == CCMPC_RISK_MODE_SUM) b_used = sum_req;   /* no allocation: the budget in use is the risk itself */

    record_plan_tests(st, hctx, X, n_act, d_min, eps_cap);

    *budget_used = b_used;
    *sum_actual_risk_out = sum_req;
    *fov_max_viol_out = fov_viol_max;
    *is_safe = (b_used <= CCMPC_TOTAL_EPS + 1.0e-8) &&
               (sum_req <= CCMPC_TOTAL_EPS + 0.005) &&
               (fov_viol_max <= 0.02);

    /* Store state for receding horizon & export U[0], X[1] with NaN guard */
    memcpy(st->delta_prev, delta_alloc, sizeof(delta_alloc));
    st->has_delta_prev = 1;
    memcpy(st->U_prev, U, sizeof(U));
    memcpy(st->X_prev, X, sizeof(X));
    st->has_u_prev = 1;

    {
        double u_lb[CCMPC_NU] = {CCMPC_U_LB_0, CCMPC_U_LB_RP, CCMPC_U_LB_RP, CCMPC_U_LB_YAW};
        double u_ub[CCMPC_NU] = {CCMPC_U_UB_0, CCMPC_U_UB_RP, CCMPC_U_UB_RP, CCMPC_U_UB_YAW};
        int finite_ok = 1;
        for (j = 0; j < CCMPC_NU; ++j) {
            if (!(U[0][j] >= -1.0e6 && U[0][j] <= 1.0e6)) finite_ok = 0;
        }
        if (finite_ok) {
            for (j = 0; j < CCMPC_NU; ++j) u_nmpc[j] = ccmpc_clamp(U[0][j], u_lb[j], u_ub[j]);
            for (k = 0; k < CCMPC_NX; ++k) x_ref_next[k] = X[1][k];
        } else {
            for (j = 0; j < CCMPC_NU; ++j) u_nmpc[j] = 0.0;
            for (k = 0; k < CCMPC_NX; ++k) x_ref_next[k] = x_hat[k];
        }
    }

    *solve_time_ms = ccmpc_now_ms() - t_start;
}

void joint_nmpc_diagnose_components(
    const CcmpcNmpcState *st,
    const double goal_state[7],
    const CcmpcHorizonContext *hctx,
    const double x_hat[CCMPC_NX],
    const double U_in[CCMPC_HORIZON][CCMPC_NU],
    int risk_mode,
    CcmpcCostDiag *diag_out,
    double delta_out[CCMPC_HORIZON][CCMPC_K_SLOTS]
) {
    CcmpcNmpcState st_copy;
    double X[CCMPC_STEPS][CCMPC_NX];
    double U_tmp[CCMPC_HORIZON][CCMPC_NU];
    double pg[3], pg_full[3], qg[4], yaw_g, yaw_step1 = 0.0;
    double q_tgt_seq[CCMPC_STEPS][4];
    double fov_n_cur[CCMPC_HORIZON][5][3];
    double delta[CCMPC_HORIZON][CCMPC_K_SLOTS];
    double z_req[CCMPC_HORIZON][CCMPC_K_SLOTS];
    int act_k[CCMPC_HORIZON * CCMPC_K_SLOTS], act_s[CCMPC_HORIZON * CCMPC_K_SLOTS];
    int slot_is_dyn[CCMPC_K_SLOTS];
    double dX_c[5][CCMPC_STEPS][CCMPC_NX];
    double gU_c[6][CCMPC_HORIZON][CCMPC_NU];
    double b[6], x_lo, x_hi, z_lo, z_hi;
    double wp[3] = {2.2, 2.2, 3.0};
    double wv[3] = {1.5, 1.5, 1.8};
    double wa = 80.0;
    double wr[3] = {2.0, 2.0, 0.5};
    double rc[4] = {0.05, 10.0, 10.0, 5.0};
    double rdu[4] = {0.05, 120.0, 120.0, 20.0};
    double D_sc[4] = {5.0e-3, 1.5e-6, 1.5e-6, 3.0e-7};
    double wk_core_arr[CCMPC_HORIZON];
    double inv_sqrt2 = 0.70710678118654752440;
    double inv_sqrt2pi = 0.39894228040143267794;
    double d_min, d_max, eps_cap, nu_tmp = 0.0;
    int n_act, k, s, i, j, f, m;

    if (!st || !diag_out) return;
    memset(diag_out, 0, sizeof(*diag_out));
    memset(dX_c, 0, sizeof(dX_c));
    memset(gU_c, 0, sizeof(gU_c));
    memcpy(&st_copy, st, sizeof(st_copy));
    st_copy.risk_mode = risk_mode;
    sync_ablation_from_state(&st_copy);

    pg_full[0] = goal_state[0]; pg_full[1] = goal_state[1]; pg_full[2] = goal_state[2];
    qg[0] = goal_state[3]; qg[1] = goal_state[4]; qg[2] = goal_state[5]; qg[3] = goal_state[6];
    yaw_g = atan2(2.0*(qg[0]*qg[3] + qg[1]*qg[2]), 1.0 - 2.0*(qg[2]*qg[2] + qg[3]*qg[3]));
    guidance_warmstart_generator(&st_copy, goal_state, hctx, x_hat, pg, U_tmp);
    compute_q_tgt_seq(&st_copy, hctx, pg, pg_full, qg, yaw_g, q_tgt_seq, &yaw_step1);

    roll_trajectory(x_hat, U_in, CCMPC_MPC_DT, X);
    build_traj_fov_normals(X, fov_n_cur);

    for (s = 0; s < CCMPC_K_SLOTS; ++s) {
        int is_d = 0;
        if (hctx->slot_active[s]) {
            double vs = ccmpc_norm3(hctx->slot_vel[s]);
            int tid = hctx->slot_track_id[s];
            if (tid >= 1 && tid <= CCMPC_MAX_TRACKS) is_d = (int)st_copy.track_dyn[tid - 1] || (vs > CCMPC_DYN_SPEED_THR);
            else if (vs > CCMPC_DYN_SPEED_THR) is_d = 1;
        }
        slot_is_dyn[s] = is_d;
    }

    n_act = build_active_cell_list(hctx, act_k, act_s);
    get_delta_bounds(n_act, &d_min, &d_max, &eps_cap);
    if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && st_copy.delta_max_override > 0.0) {
        d_max = ccmpc_clamp(st_copy.delta_max_override, d_min, eps_cap < 0.49 ? eps_cap : 0.49);
    }
    init_risk_matrix(&st_copy, hctx, act_k, act_s, n_act, delta);
    compute_z_req_matrix(hctx, delta, z_req);
    if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && n_act > 0) {
        nu_tmp = st_copy.last_kkt_nu;
        solve_delta_kkt_exact(X, hctx, act_k, act_s, n_act, d_min, d_max, eps_cap, delta, z_req, &nu_tmp, NULL);
    }
    if (delta_out) memcpy(delta_out, delta, sizeof(delta));

    env_get_corridor_bounds(b);
    x_lo = b[0] + 0.30; x_hi = b[1] - 0.30;
    z_lo = b[4] + 0.28; z_hi = b[5] - 0.28;
    for (k = 0; k < CCMPC_HORIZON; ++k) wk_core_arr[k] = 1.0 + 1.5 * exp(-0.35 * (double)k);

    for (k = 0; k < CCMPC_STEPS; ++k) {
        double sc = (k == CCMPC_HORIZON) ? 6.0 : 1.0;
        double qd = X[k][6]*q_tgt_seq[k][0] + X[k][7]*q_tgt_seq[k][1]
                  + X[k][8]*q_tgt_seq[k][2] + X[k][9]*q_tgt_seq[k][3];
        double e_term = 0.0;
        for (j = 0; j < 3; ++j) {
            double ep = X[k][j] - pg[j];
            e_term += wp[j]*ep*ep + wv[j]*X[k][3+j]*X[k][3+j] + wr[j]*X[k][10+j]*X[k][10+j];
            dX_c[0][k][j]     += sc * 2.0 * wp[j] * ep;
            dX_c[0][k][3 + j] += sc * 2.0 * wv[j] * X[k][3 + j];
            dX_c[0][k][10+ j] += sc * 2.0 * wr[j] * X[k][10 + j];
        }
        for (j = 0; j < 4; ++j) dX_c[0][k][6 + j] += -sc * 2.0 * wa * qd * q_tgt_seq[k][j];
        diag_out->cost[0] += sc * (e_term + wa * (1.0 - qd * qd));

        if (k >= 1) {
            double v_spd = sqrt(X[k][3]*X[k][3] + X[k][4]*X[k][4] + X[k][5]*X[k][5] + 1.0e-8);
            if (v_spd > CCMPC_SPEED_CAP_MPS) {
                double dp_v, dpp_v, cv;
                diag_out->cost[0] += c1_hinge_penalty(v_spd - CCMPC_SPEED_CAP_MPS, 4000.0, 0.15, 2.0e4, &dp_v, &dpp_v);
                cv = dp_v / v_spd;
                dX_c[0][k][3] += cv * X[k][3];
                dX_c[0][k][4] += cv * X[k][4];
                dX_c[0][k][5] += cv * X[k][5];
            }
            if (X[k][4] < -0.20) {
                double ev = X[k][4] + 0.20;
                diag_out->cost[0] += 10.0 * ev * ev;
                dX_c[0][k][4] += 20.0 * ev;
            }
        }
        if (X[k][0] < x_lo) { double v = X[k][0] - x_lo; diag_out->cost[0] += 3.0e5 * v * v; dX_c[0][k][0] += 6.0e5 * v; }
        if (X[k][0] > x_hi) { double v = X[k][0] - x_hi; diag_out->cost[0] += 3.0e5 * v * v; dX_c[0][k][0] += 6.0e5 * v; }
        if (X[k][2] < z_lo) { double v = X[k][2] - z_lo; diag_out->cost[0] += 3.0e5 * v * v; dX_c[0][k][2] += 6.0e5 * v; }
        if (X[k][2] > z_hi) { double v = X[k][2] - z_hi; diag_out->cost[0] += 3.0e5 * v * v; dX_c[0][k][2] += 6.0e5 * v; }

        if (k >= 1) {
            double r33 = X[k][6]*X[k][6] - X[k][7]*X[k][7] - X[k][8]*X[k][8] + X[k][9]*X[k][9];
            if (r33 < CCMPC_TILT_COS_MIN) {
                double vt = CCMPC_TILT_COS_MIN - r33;
                double ct = -2.0 * CCMPC_TILT_WEIGHT * vt;
                diag_out->cost[0] += CCMPC_TILT_WEIGHT * vt * vt;
                dX_c[0][k][6] += ct * ( 2.0 * X[k][6]);
                dX_c[0][k][7] += ct * (-2.0 * X[k][7]);
                dX_c[0][k][8] += ct * (-2.0 * X[k][8]);
                dX_c[0][k][9] += ct * ( 2.0 * X[k][9]);
            }

            for (s = 0; s < CCMPC_K_SLOTS; ++s) {
                double y[3], dw, sig_w;
                double c_core = 0.0, c_prob = 0.0, c_dist = 0.0;
                const double *S = hctx->slot_s_mat[s];
                double Sy[3];
                if (!hctx->slot_active[s]) continue;
                compute_whitened_dist(X[k], hctx->slot_pred[s][k], S, y, &dw);
                sig_w = hctx->slot_sigma_w[k][s];
                Sy[0] = S[0]*y[0] + S[1]*y[1] + S[2]*y[2];
                Sy[1] = S[3]*y[0] + S[4]*y[1] + S[5]*y[2];
                Sy[2] = S[6]*y[0] + S[7]*y[1] + S[8]*y[2];

                if (sig_w > 1.0e-12) {
                    double dk = delta[k - 1][s];
                    double r_safe = 1.0 + z_req[k - 1][s] * sig_w;
                    double gw = r_safe - dw;
                    double z = (dw - 1.0) / sig_w;
                    if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED) {
                        diag_out->cost[2] += 2.0 * dk * dk;
                    }
                    if (g_abl.enable_dist && gw > 0.0) {
                        double dp_gw, dpp_gw;
                        diag_out->cost[3] += c1_hinge_penalty(gw, 1700.0, 0.02, 1100.0, &dp_gw, &dpp_gw);
                        c_dist = -dp_gw / dw;
                    }
                    if (g_abl.enable_prob && z <= 6.5) {
                        double p_req = 0.5 * fast_erfc(z * inv_sqrt2);
                        double g = p_req - dk;
                        if (g > 0.0) {
                            double dp_p, dpp_p, dp_ddw;
                            dp_ddw = -(inv_sqrt2pi / sig_w) * exp(-0.5 * z * z);
                            diag_out->cost[2] += c1_hinge_penalty(g, 42000.0, 0.003, 4.5e5, &dp_p, &dpp_p);
                            c_prob = (dp_p * dp_ddw) / dw;
                        }
                    }
                }
                if (g_abl.core_weight > 0.0) {
                    double core_on = slot_is_dyn[s] ? (CCMPC_CORE_ONSET_W + 0.06) : CCMPC_CORE_ONSET_W;
                    if (dw < core_on) {
                        double wk_core = wk_core_arr[k - 1];
                        double gc = core_on - dw;
                        diag_out->cost[1] += (wk_core * g_abl.core_weight) * gc * gc;
                        c_core = -2.0 * (wk_core * g_abl.core_weight) * gc / dw;
                    }
                }
                for (j = 0; j < 3; ++j) {
                    dX_c[1][k][j] += c_core * Sy[j];
                    dX_c[2][k][j] += c_prob * Sy[j];
                    dX_c[3][k][j] += c_dist * Sy[j];
                }
            }

            for (f = 0; g_abl.enable_fov && f < 5; ++f) {
                double rhs_f = (f < 4) ? CCMPC_FOV_APEX_TOL : CCMPC_RANGE_MAX;
                double vf = fov_n_cur[k - 1][f][0] * (X[k][0] - X[k - 1][0])
                          + fov_n_cur[k - 1][f][1] * (X[k][1] - X[k - 1][1])
                          + fov_n_cur[k - 1][f][2] * (X[k][2] - X[k - 1][2])
                          - rhs_f;
                double vf_eff = vf + 0.016;
                if (vf_eff > 0.0) {
                    double gf, gf_pp;
                    diag_out->cost[4] += c1_hinge_penalty(vf_eff, 122000.0, 0.017, 1.25e6, &gf, &gf_pp);
                    for (j = 0; j < 3; ++j) {
                        dX_c[4][k][j]     += gf * fov_n_cur[k - 1][f][j];
                        dX_c[4][k - 1][j] -= gf * fov_n_cur[k - 1][f][j];
                    }
                }
            }
        }
    }

    /* Adjoint backprop for each of the 5 state-dependent components + direct control gradient */
    {
        double lam_c[5][CCMPC_NX];
        for (m = 0; m < 5; ++m) {
            for (j = 0; j < CCMPC_NX; ++j) lam_c[m][j] = dX_c[m][CCMPC_HORIZON][j];
        }
        for (k = CCMPC_HORIZON - 1; k >= 0; --k) {
            double Ak[CCMPC_NX * CCMPC_NX], Bk[CCMPC_NX * CCMPC_NU];
            for (j = 0; j < CCMPC_NU; ++j) {
                double uk = U_in[k][j];
                diag_out->cost[5] += rc[j] * uk * uk;
                gU_c[5][k][j] = 2.0 * rc[j] * uk;
                if (k < CCMPC_HORIZON - 1) {
                    double duk = U_in[k + 1][j] - uk;
                    diag_out->cost[5] += rdu[j] * duk * duk;
                    gU_c[5][k][j] -= 2.0 * rdu[j] * duk;
                }
                if (k > 0) {
                    double duk_p = uk - U_in[k - 1][j];
                    gU_c[5][k][j] += 2.0 * rdu[j] * duk_p;
                }
            }
            quad_rk4_jacobian(X[k], U_in[k], CCMPC_MPC_DT, Ak, Bk);
            for (m = 0; m < 5; ++m) {
                double lam_new[CCMPC_NX];
                for (j = 0; j < CCMPC_NU; ++j) {
                    double s_val = 0.0;
                    for (i = 0; i < CCMPC_NX; ++i) s_val += Bk[i * CCMPC_NU + j] * lam_c[m][i];
                    gU_c[m][k][j] = s_val;
                }
                for (j = 0; j < CCMPC_NX; ++j) {
                    double s_val = dX_c[m][k][j];
                    for (i = 0; i < CCMPC_NX; ++i) s_val += Ak[i * CCMPC_NX + j] * lam_c[m][i];
                    lam_new[j] = s_val;
                }
                for (j = 0; j < CCMPC_NX; ++j) lam_c[m][j] = lam_new[j];
            }
        }
    }

    {
        double tot_r2 = 0.0, tot_s2 = 0.0;
        for (m = 0; m < 6; ++m) {
            double r2 = 0.0, s2 = 0.0;
            diag_out->total_cost += diag_out->cost[m];
            for (k = 0; k < CCMPC_HORIZON; ++k) {
                for (j = 0; j < CCMPC_NU; ++j) {
                    double gv = gU_c[m][k][j];
                    double sgv = D_sc[j] * gv;
                    r2 += gv * gv;
                    s2 += sgv * sgv;
                }
            }
            diag_out->grad_norm_raw[m] = sqrt(r2);
            diag_out->grad_norm_scaled[m] = sqrt(s2);
        }
        for (k = 0; k < CCMPC_HORIZON; ++k) {
            for (j = 0; j < CCMPC_NU; ++j) {
                double gv = 0.0;
                for (m = 0; m < 6; ++m) gv += gU_c[m][k][j];
                tot_r2 += gv * gv;
                tot_s2 += (D_sc[j] * gv) * (D_sc[j] * gv);
            }
        }
        diag_out->total_grad_norm_raw = sqrt(tot_r2);
        diag_out->total_grad_norm_scaled = sqrt(tot_s2);
    }
}

void joint_nmpc_compare_opt_vs_uni_frozen(
    const CcmpcNmpcState *st_in,
    const double goal_state[7],
    const CcmpcHorizonContext *hctx,
    const double x_hat[CCMPC_NX],
    double *delta_l2_diff,
    double *u_l2_diff,
    double *u0_l2_diff,
    double *x_max_pos_diff,
    double *x_mean_pos_diff
) {
    CcmpcNmpcState st_copy;
    double U_opt[CCMPC_HORIZON][CCMPC_NU], U_uni[CCMPC_HORIZON][CCMPC_NU];
    double X_opt[CCMPC_STEPS][CCMPC_NX], X_uni[CCMPC_STEPS][CCMPC_NX];
    double U_tmp[CCMPC_HORIZON][CCMPC_NU];
    double d_opt[CCMPC_HORIZON][CCMPC_K_SLOTS], d_uni[CCMPC_HORIZON][CCMPC_K_SLOTS];
    double z_opt[CCMPC_HORIZON][CCMPC_K_SLOTS], z_uni[CCMPC_HORIZON][CCMPC_K_SLOTS];
    double pg[3], pg_full[3], qg[4], yaw_g, yaw_step1 = 0.0;
    double q_tgt_seq[CCMPC_STEPS][4];
    int act_k[CCMPC_HORIZON * CCMPC_K_SLOTS], act_s[CCMPC_HORIZON * CCMPC_K_SLOTS];
    int slot_is_dyn[CCMPC_K_SLOTS];
    double d_min, d_max, eps_cap, nu_opt = 0.0;
    double dd2 = 0.0, du2 = 0.0, du02 = 0.0, max_dp = 0.0, sum_dp = 0.0;
    int n_act, k, s, j;

    if (!st_in) return;
    memcpy(&st_copy, st_in, sizeof(st_copy));
    sync_ablation_from_state(&st_copy);

    pg_full[0] = goal_state[0]; pg_full[1] = goal_state[1]; pg_full[2] = goal_state[2];
    qg[0] = goal_state[3]; qg[1] = goal_state[4]; qg[2] = goal_state[5]; qg[3] = goal_state[6];
    yaw_g = atan2(2.0*(qg[0]*qg[3] + qg[1]*qg[2]), 1.0 - 2.0*(qg[2]*qg[2] + qg[3]*qg[3]));
    guidance_warmstart_generator(&st_copy, goal_state, hctx, x_hat, pg, U_tmp);
    compute_q_tgt_seq(&st_copy, hctx, pg, pg_full, qg, yaw_g, q_tgt_seq, &yaw_step1);

    /* Identical warm-start U for both modes */
    if (st_copy.has_u_prev) {
        for (k = 0; k < CCMPC_HORIZON; ++k) {
            int src_k = (k + 1 < CCMPC_HORIZON) ? (k + 1) : (CCMPC_HORIZON - 1);
            for (j = 0; j < CCMPC_NU; ++j) {
                U_opt[k][j] = st_copy.U_prev[src_k][j];
                U_uni[k][j] = st_copy.U_prev[src_k][j];
            }
        }
    } else {
        memcpy(U_opt, U_tmp, sizeof(U_opt));
        memcpy(U_uni, U_tmp, sizeof(U_uni));
    }
    roll_trajectory(x_hat, U_opt, CCMPC_MPC_DT, X_opt);
    memcpy(X_uni, X_opt, sizeof(X_uni));

    for (s = 0; s < CCMPC_K_SLOTS; ++s) {
        int is_d = 0;
        if (hctx->slot_active[s]) {
            double vs = ccmpc_norm3(hctx->slot_vel[s]);
            int tid = hctx->slot_track_id[s];
            if (tid >= 1 && tid <= CCMPC_MAX_TRACKS) is_d = (int)st_copy.track_dyn[tid - 1] || (vs > CCMPC_DYN_SPEED_THR);
            else if (vs > CCMPC_DYN_SPEED_THR) is_d = 1;
        }
        slot_is_dyn[s] = is_d;
    }

    n_act = build_active_cell_list(hctx, act_k, act_s);
    get_delta_bounds(n_act, &d_min, &d_max, &eps_cap);
    if (st_copy.delta_max_override > 0.0) {
        d_max = ccmpc_clamp(st_copy.delta_max_override, d_min, eps_cap < 0.49 ? eps_cap : 0.49);
    }

    /* Uniform risk matrix */
    st_copy.risk_mode = CCMPC_RISK_MODE_UNIFORM;
    init_risk_matrix(&st_copy, hctx, act_k, act_s, n_act, d_uni);
    compute_z_req_matrix(hctx, d_uni, z_uni);

    /* Optimized risk matrix */
    st_copy.risk_mode = CCMPC_RISK_MODE_OPTIMIZED;
    init_risk_matrix(&st_copy, hctx, act_k, act_s, n_act, d_opt);
    compute_z_req_matrix(hctx, d_opt, z_opt);
    nu_opt = st_copy.last_kkt_nu;

    run_spg_opt(x_hat, U_uni, X_uni, d_uni, pg, hctx, z_uni, q_tgt_seq, slot_is_dyn,
                act_k, act_s, n_act, CCMPC_RISK_MODE_UNIFORM, 26, 64, d_min, d_max, eps_cap, NULL, NULL);
    run_spg_opt(x_hat, U_opt, X_opt, d_opt, pg, hctx, z_opt, q_tgt_seq, slot_is_dyn,
                act_k, act_s, n_act, CCMPC_RISK_MODE_OPTIMIZED, 26, 64, d_min, d_max, eps_cap, &nu_opt, NULL);

    for (k = 0; k < CCMPC_HORIZON; ++k) {
        for (s = 0; s < CCMPC_K_SLOTS; ++s) {
            double dd = d_opt[k][s] - d_uni[k][s];
            dd2 += dd * dd;
        }
        for (j = 0; j < CCMPC_NU; ++j) {
            double du = U_opt[k][j] - U_uni[k][j];
            du2 += du * du;
            if (k == 0) du02 += du * du;
        }
    }
    for (k = 1; k < CCMPC_STEPS; ++k) {
        double dx = X_opt[k][0] - X_uni[k][0];
        double dy = X_opt[k][1] - X_uni[k][1];
        double dz = X_opt[k][2] - X_uni[k][2];
        double dp = sqrt(dx*dx + dy*dy + dz*dz);
        if (dp > max_dp) max_dp = dp;
        sum_dp += dp;
    }

    if (delta_l2_diff) *delta_l2_diff = sqrt(dd2);
    if (u_l2_diff) *u_l2_diff = sqrt(du2);
    if (u0_l2_diff) *u0_l2_diff = sqrt(du02);
    if (x_max_pos_diff) *x_max_pos_diff = max_dp;
    if (x_mean_pos_diff) *x_mean_pos_diff = sum_dp / (double)CCMPC_HORIZON;
}

void joint_nmpc_test_narrow_gate(
    double gate_dw_center,
    double sigma_w_gate,
    double d_max_in,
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
    CcmpcHorizonContext hctx;
    CcmpcNmpcState st_tmp;
    double x0[CCMPC_NX], goal7[7], pg[3], q_tgt_seq[CCMPC_STEPS][4];
    double U[CCMPC_HORIZON][CCMPC_NU], X[CCMPC_STEPS][CCMPC_NX];
    double delta[CCMPC_HORIZON][CCMPC_K_SLOTS], z_req[CCMPC_HORIZON][CCMPC_K_SLOTS];
    int act_k[CCMPC_HORIZON * CCMPC_K_SLOTS], act_s[CCMPC_HORIZON * CCMPC_K_SLOTS];
    int slot_is_dyn[CCMPC_K_SLOTS];
    double r_eff = 0.50;
    double x_gate = gate_dw_center * r_eff;
    double y_gate = 0.65;
    double d_min, d_max, eps_cap, nu_tmp = 0.0, kkt_res = 0.0;
    double inv_sqrt2 = 0.70710678118654752440;
    double sum_d = 0.0, sum_p = 0.0, max_cv = 0.0, min_dw = 1.0e9, y_max = -1.0e9;
    int n_act, k, s;

    memset(&hctx, 0, sizeof(hctx));
    joint_nmpc_init(&st_tmp);
    st_tmp.risk_mode = risk_mode;
    st_tmp.enable_apf = 0;
    st_tmp.enable_homotopy = 0;
    st_tmp.enable_fov = 0;
    st_tmp.enable_prob_penalty = 1;
    st_tmp.enable_dist_penalty = use_dist_penalty ? 1 : 0;
    st_tmp.core_weight_override = 0.0;
    sync_ablation_from_state(&st_tmp);

    /* Initial state: facing +y at (0, 0, 1.30) with forward speed 0.6 m/s */
    memset(x0, 0, sizeof(x0));
    x0[0] = 0.0; x0[1] = 0.0; x0[2] = 1.30;
    x0[3] = 0.0; x0[4] = 0.60; x0[5] = 0.0;
    x0[6] = cos(CCMPC_PI / 4.0); x0[7] = 0.0; x0[8] = 0.0; x0[9] = sin(CCMPC_PI / 4.0);

    /* Goal straight ahead behind the narrow gate */
    pg[0] = 0.0; pg[1] = 2.20; pg[2] = 1.30;
    goal7[0] = pg[0]; goal7[1] = pg[1]; goal7[2] = pg[2];
    goal7[3] = x0[6]; goal7[4] = 0.0; goal7[5] = 0.0; goal7[6] = x0[9];

    for (k = 0; k < CCMPC_STEPS; ++k) {
        q_tgt_seq[k][0] = x0[6]; q_tgt_seq[k][1] = 0.0;
        q_tgt_seq[k][2] = 0.0;   q_tgt_seq[k][3] = x0[9];
    }

    /* 2 symmetric tall pillars forming the narrow gate + 8 distant static obstacles (total 200 active cells) */
    for (s = 0; s < CCMPC_K_SLOTS; ++s) {
        hctx.slot_active[s] = 1;
        hctx.slot_track_id[s] = s + 1;
        slot_is_dyn[s] = 0;
        hctx.slot_s_mat[s][0] = 1.0 / r_eff;
        hctx.slot_s_mat[s][4] = 1.0 / r_eff;
        hctx.slot_s_mat[s][8] = 1.0 / 1.80; /* tall pillar: cannot fly over/under */
        for (k = 0; k < CCMPC_STEPS; ++k) {
            if (s == 0) {
                hctx.slot_pred[s][k][0] = -x_gate;
                hctx.slot_pred[s][k][1] = y_gate;
                hctx.slot_pred[s][k][2] = 1.30;
            } else if (s == 1) {
                hctx.slot_pred[s][k][0] =  x_gate;
                hctx.slot_pred[s][k][1] = y_gate;
                hctx.slot_pred[s][k][2] = 1.30;
            } else {
                hctx.slot_pred[s][k][0] = (s % 2 == 0) ? -1.5 : 1.5;
                hctx.slot_pred[s][k][1] = 10.0 + 1.5 * (double)s;
                hctx.slot_pred[s][k][2] = 1.30;
            }
            hctx.slot_sigma_w[k][s] = sigma_w_gate;
        }
    }

    /* Identical straight-through warm-start U for both UNIFORM and OPTIMIZED */
    build_t0_pd_controls(x0, goal7, U, X);

    n_act = build_active_cell_list(&hctx, act_k, act_s);
    get_delta_bounds(n_act, &d_min, &d_max, &eps_cap);
    if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && d_max_in > 0.0) {
        d_max = ccmpc_clamp(d_max_in, d_min, eps_cap < 0.49 ? eps_cap : 0.49);
    }
    init_risk_matrix(&st_tmp, &hctx, act_k, act_s, n_act, delta);
    compute_z_req_matrix(&hctx, delta, z_req);

    run_spg_opt(
        x0, U, X, delta, pg, &hctx, z_req, q_tgt_seq, slot_is_dyn,
        act_k, act_s, n_act, risk_mode, 40, 140, d_min, d_max, eps_cap,
        (risk_mode == CCMPC_RISK_MODE_OPTIMIZED) ? &nu_tmp : NULL,
        (risk_mode == CCMPC_RISK_MODE_OPTIMIZED) ? &kkt_res : NULL
    );

    for (k = 1; k < CCMPC_STEPS; ++k) {
        if (X[k][1] > y_max) y_max = X[k][1];
        for (s = 0; s < CCMPC_K_SLOTS; ++s) {
            double y[3], dw, sw, p_req, dk, cv;
            compute_whitened_dist(X[k], hctx.slot_pred[s][k], hctx.slot_s_mat[s], y, &dw);
            if (dw < min_dw) min_dw = dw;
            sw = hctx.slot_sigma_w[k][s];
            p_req = 0.5 * ccmpc_erfc(((dw - 1.0) / sw) * inv_sqrt2);
            dk = delta[k - 1][s];
            sum_d += dk;
            sum_p += p_req;
            cv = p_req - dk;
            if (cv > max_cv) max_cv = cv;
        }
    }

    if (y_end_out) *y_end_out = X[CCMPC_HORIZON][1];
    if (y_max_out) *y_max_out = y_max;
    if (min_dw_out) *min_dw_out = min_dw;
    if (sum_delta_out) *sum_delta_out = sum_d;
    if (sum_risk_out) *sum_risk_out = sum_p;
    if (max_cell_viol_out) *max_cell_viol_out = max_cv;
    if (kkt_res_out) *kkt_res_out = kkt_res;
    if (hard_feasible_out) {
        *hard_feasible_out = (sum_d <= CCMPC_TOTAL_EPS + 1.0e-7) &&
                             (sum_p <= CCMPC_TOTAL_EPS + 1.0e-4) &&
                             (max_cv <= 1.0e-4) &&
                             (min_dw >= 1.0);
    }
}

static double compute_true_normal_sigma_w(
    const double xk[CCMPC_NX],
    const CcmpcHorizonContext *hctx,
    int k,
    int s,
    const double y[3],
    double dw
) {
    const double *S = hctx->slot_s_mat[s];
    double nw[3], zv[3], sig_w2 = 0.0;
    int r, c;
    if (dw > 1.0e-8) {
        nw[0] = y[0] / dw;
        nw[1] = y[1] / dw;
        nw[2] = y[2] / dw;
    } else {
        return hctx->slot_sigma_w[k][s];
    }
    zv[0] = S[0]*nw[0] + S[1]*nw[1] + S[2]*nw[2];
    zv[1] = S[3]*nw[0] + S[4]*nw[1] + S[5]*nw[2];
    zv[2] = S[6]*nw[0] + S[7]*nw[1] + S[8]*nw[2];
    for (r = 0; r < 3; ++r) {
        for (c = 0; c < 3; ++c) {
            double p_rel = 0.5 * (hctx->P_veh_pos[k][r*3 + c] + hctx->P_veh_pos[k][c*3 + r])
                         + hctx->slot_Po_pos[k][s][r*3 + c];
            sig_w2 += zv[r] * p_rel * zv[c];
        }
    }
    (void)xk;
    return sqrt(sig_w2 > 1.0e-12 ? sig_w2 : 1.0e-12);
}

static void eval_traj_direct_feas(
    const double X[CCMPC_STEPS][CCMPC_NX],
    const CcmpcHorizonContext *hctx,
    int k_start,
    int k_end,
    double d_min,
    double d_max_cell,
    double eps_budget,
    int use_true_normal,
    double step_viol_out[CCMPC_HORIZON],
    double *sum_dreq_out,
    double *sum_p_out,
    double *max_cell_excess_out,
    double *min_dw_out,
    double *sigma_rel_diff_max_out,
    int *wall_ok_out,
    int *direct_feas_out
) {
    double inv_sqrt2 = 0.70710678118654752440;
    double b[6];
    double sum_dreq = 0.0, sum_p = 0.0, max_exc = 0.0, min_dw = 1.0e9, max_srel = 0.0;
    int wall_ok = 1;
    int k, s;

    env_get_corridor_bounds(b);
    if (step_viol_out) {
        for (k = 0; k < CCMPC_HORIZON; ++k) step_viol_out[k] = 0.0;
    }
    if (k_start < 1) k_start = 1;
    if (k_end > CCMPC_HORIZON) k_end = CCMPC_HORIZON;

    for (k = k_start; k <= k_end; ++k) {
        double step_max_exc = 0.0;
        double wm = CCMPC_DRONE_R + 0.08;
        if (X[k][0] < b[0] + wm || X[k][0] > b[1] - wm ||
            X[k][1] < b[2] + wm || X[k][1] > b[3] - wm ||
            X[k][2] < b[4] + wm || X[k][2] > b[5] - wm) {
            wall_ok = 0;
        }
        for (s = 0; s < CCMPC_K_SLOTS; ++s) {
            double y[3], dw, sw_seed, sw, p_ks, d_req, exc, srel;
            if (!hctx->slot_active[s] || hctx->slot_sigma_w[k][s] <= 1.0e-12) continue;
            compute_whitened_dist(X[k], hctx->slot_pred[s][k], hctx->slot_s_mat[s], y, &dw);
            if (dw < min_dw) min_dw = dw;
            sw_seed = hctx->slot_sigma_w[k][s];
            sw = use_true_normal ? compute_true_normal_sigma_w(X[k], hctx, k, s, y, dw) : sw_seed;
            if (use_true_normal && sw_seed > 1.0e-12) {
                srel = fabs(sw - sw_seed) / sw_seed;
                if (srel > max_srel) max_srel = srel;
            }
            p_ks = 0.5 * ccmpc_erfc(((dw - 1.0) / sw) * inv_sqrt2);
            d_req = (p_ks > d_min) ? p_ks : d_min;
            sum_dreq += d_req;
            sum_p += p_ks;
            exc = (d_req > d_max_cell) ? (d_req - d_max_cell) : 0.0;
            if (exc > max_exc) max_exc = exc;
            if (exc > step_max_exc) step_max_exc = exc;
        }
        if (step_viol_out) step_viol_out[k - 1] = step_max_exc;
    }

    if (sum_dreq_out) *sum_dreq_out = sum_dreq;
    if (sum_p_out) *sum_p_out = sum_p;
    if (max_cell_excess_out) *max_cell_excess_out = max_exc;
    if (min_dw_out) *min_dw_out = min_dw;
    if (sigma_rel_diff_max_out) *sigma_rel_diff_max_out = max_srel;
    if (wall_ok_out) *wall_ok_out = wall_ok;
    if (direct_feas_out) {
        *direct_feas_out = wall_ok && (min_dw >= 1.0) &&
                           (max_exc <= 1.0e-6) &&
                           (sum_dreq <= eps_budget + 1.0e-6);
    }
}

static void eval_traj_feasibility(
    const double X[CCMPC_STEPS][CCMPC_NX],
    const CcmpcHorizonContext *hctx,
    const double delta[CCMPC_HORIZON][CCMPC_K_SLOTS],
    double *sum_d_out,
    double *sum_p_out,
    double *max_cv_out,
    double *min_dw_out,
    int *wall_ok_out
) {
    double inv_sqrt2 = 0.70710678118654752440;
    double b[6];
    double sum_d = 0.0, sum_p = 0.0, max_cv = 0.0, min_dw = 1.0e9;
    int wall_ok = 1;
    int k, s;

    env_get_corridor_bounds(b);
    for (k = 1; k < CCMPC_STEPS; ++k) {
        if (X[k][0] < b[0] + 0.14 || X[k][0] > b[1] - 0.14 ||
            X[k][2] < b[4] + 0.14 || X[k][2] > b[5] - 0.14) {
            wall_ok = 0;
        }
        for (s = 0; s < CCMPC_K_SLOTS; ++s) {
            double y[3], dw, sw, p_ks, dk, cv;
            if (!hctx->slot_active[s] || hctx->slot_sigma_w[k][s] <= 1.0e-12) continue;
            compute_whitened_dist(X[k], hctx->slot_pred[s][k], hctx->slot_s_mat[s], y, &dw);
            if (dw < min_dw) min_dw = dw;
            sw = hctx->slot_sigma_w[k][s];
            p_ks = 0.5 * ccmpc_erfc(((dw - 1.0) / sw) * inv_sqrt2);
            dk = delta[k - 1][s];
            sum_d += dk;
            sum_p += p_ks;
            cv = p_ks - dk;
            if (cv > max_cv) max_cv = cv;
        }
    }
    *sum_d_out = sum_d;
    *sum_p_out = sum_p;
    *max_cv_out = max_cv;
    *min_dw_out = min_dw;
    *wall_ok_out = wall_ok;
}

static void build_escape_candidate_U(
    const double x_hat[CCMPC_NX],
    const double v_des[3],
    double U_out[CCMPC_HORIZON][CCMPC_NU]
) {
    double xc[CCMPC_NX];
    double r0, p0, yaw0;
    int i, k;
    for (i = 0; i < CCMPC_NX; ++i) xc[i] = x_hat[i];
    ccmpc_quat_to_euler(&x_hat[6], &r0, &p0, &yaw0);
    (void)r0; (void)p0;

    for (k = 0; k < CCMPC_HORIZON; ++k) {
        double roll, pitch, yaw, axb, ayb, rd, pd, ye;
        double ad[3], uk[4];
        ccmpc_quat_to_euler(&xc[6], &roll, &pitch, &yaw);
        ad[0] = 3.2 * (v_des[0] - xc[3]);
        ad[1] = 3.2 * (v_des[1] - xc[4]);
        ad[2] = 3.5 * (v_des[2] - xc[5]);
        axb =  cos(yaw)*ad[0] + sin(yaw)*ad[1];
        ayb = -sin(yaw)*ad[0] + cos(yaw)*ad[1];
        rd = ccmpc_clamp(-ayb / CCMPC_G, -0.35, 0.35);
        pd = ccmpc_clamp( axb / CCMPC_G, -0.35, 0.35);
        ye = atan2(sin(yaw0 - yaw), cos(yaw0 - yaw));
        uk[0] = ccmpc_clamp(CCMPC_MASS * ad[2], CCMPC_U_LB_0, CCMPC_U_UB_0);
        uk[1] = ccmpc_clamp(0.0045*(rd - roll)  - 0.0009*xc[10], CCMPC_U_LB_RP,  CCMPC_U_UB_RP);
        uk[2] = ccmpc_clamp(0.0045*(pd - pitch) - 0.0009*xc[11], CCMPC_U_LB_RP,  CCMPC_U_UB_RP);
        uk[3] = ccmpc_clamp(0.0006*ye           - 0.0003*xc[12], CCMPC_U_LB_YAW, CCMPC_U_UB_YAW);
        U_out[k][0] = uk[0]; U_out[k][1] = uk[1]; U_out[k][2] = uk[2]; U_out[k][3] = uk[3];
        quad_rk4_step(xc, uk, CCMPC_MPC_DT, xc);
    }
}

static void compute_ff_pd_track_step(
    const double xc[CCMPC_NX],
    const double xref[CCMPC_NX],
    const double u_ff[CCMPC_NU],
    double uk[CCMPC_NU]
) {
    double r_c, p_c, y_c, r_r, p_r, y_r;
    double ax, ay, az, axb, ayb, dr, dp, dy;
    ccmpc_quat_to_euler(&xc[6], &r_c, &p_c, &y_c);
    ccmpc_quat_to_euler(&xref[6], &r_r, &p_r, &y_r);
    ax = 2.5 * (xref[0] - xc[0]) + 2.0 * (xref[3] - xc[3]);
    ay = 2.5 * (xref[1] - xc[1]) + 2.0 * (xref[4] - xc[4]);
    az = 3.0 * (xref[2] - xc[2]) + 2.2 * (xref[5] - xc[5]);
    axb =  cos(y_c)*ax + sin(y_c)*ay;
    ayb = -sin(y_c)*ax + cos(y_c)*ay;
    dr = ccmpc_clamp((r_r - r_c) - ayb / CCMPC_G, -0.25, 0.25);
    dp = ccmpc_clamp((p_r - p_c) + axb / CCMPC_G, -0.25, 0.25);
    dy = atan2(sin(y_r - y_c), cos(y_r - y_c));
    uk[0] = ccmpc_clamp(u_ff[0] + CCMPC_MASS * az, CCMPC_U_LB_0, CCMPC_U_UB_0);
    uk[1] = ccmpc_clamp(u_ff[1] + 0.0035*dr + 0.0007*(xref[10] - xc[10]), CCMPC_U_LB_RP,  CCMPC_U_UB_RP);
    uk[2] = ccmpc_clamp(u_ff[2] + 0.0035*dp + 0.0007*(xref[11] - xc[11]), CCMPC_U_LB_RP,  CCMPC_U_UB_RP);
    uk[3] = ccmpc_clamp(u_ff[3] + 0.0005*dy + 0.0002*(xref[12] - xc[12]), CCMPC_U_LB_YAW, CCMPC_U_UB_YAW);
}

static void compute_vel_escape_step(
    const double xc[CCMPC_NX],
    const double v_des[3],
    double yaw_tgt,
    double uk[CCMPC_NU]
) {
    double roll, pitch, yaw, axb, ayb, rd, pd, ye;
    double ad[3];
    ccmpc_quat_to_euler(&xc[6], &roll, &pitch, &yaw);
    ad[0] = 3.2 * (v_des[0] - xc[3]);
    ad[1] = 3.2 * (v_des[1] - xc[4]);
    ad[2] = 3.5 * (v_des[2] - xc[5]);
    axb =  cos(yaw)*ad[0] + sin(yaw)*ad[1];
    ayb = -sin(yaw)*ad[0] + cos(yaw)*ad[1];
    rd = ccmpc_clamp(-ayb / CCMPC_G, -0.35, 0.35);
    pd = ccmpc_clamp( axb / CCMPC_G, -0.35, 0.35);
    ye = atan2(sin(yaw_tgt - yaw), cos(yaw_tgt - yaw));
    uk[0] = ccmpc_clamp(CCMPC_MASS * ad[2], CCMPC_U_LB_0, CCMPC_U_UB_0);
    uk[1] = ccmpc_clamp(0.0045*(rd - roll)  - 0.0009*xc[10], CCMPC_U_LB_RP,  CCMPC_U_UB_RP);
    uk[2] = ccmpc_clamp(0.0045*(pd - pitch) - 0.0009*xc[11], CCMPC_U_LB_RP,  CCMPC_U_UB_RP);
    uk[3] = ccmpc_clamp(0.0006*ye           - 0.0003*xc[12], CCMPC_U_LB_YAW, CCMPC_U_UB_YAW);
}

static int psf_certify_u0(
    const double x_hat[CCMPC_NX],
    const double u0[CCMPC_NU],
    const double U_nom[CCMPC_HORIZON][CCMPC_NU],
    const double X_ref[CCMPC_STEPS][CCMPC_NX],
    const CcmpcHorizonContext *hctx,
    int H_sf,
    const double v_cands[6][3],
    int only_bk_idx, /* -1: test all 0..6, >=0: test only bk=0 and bk=only_bk_idx+1 */
    double d_min,
    double d_max_eff,
    double eps_cap,
    double X_best_out[CCMPC_STEPS][CCMPC_NX],
    double *best_sum_dreq_out,
    double *best_sum_p_out,
    double *best_max_exc_out,
    double *best_score_out
) {
    double X_try[CCMPC_STEPS][CCMPC_NX];
    double r0, p0, yaw0;
    int bk, k, i;
    int any_feas = 0;
    double best_sc = 1.0e18;
    double best_sd = 0.0, best_sp = 0.0, best_me = 1.0;

    if (H_sf < 1) H_sf = 1;
    if (H_sf > CCMPC_HORIZON) H_sf = CCMPC_HORIZON;
    ccmpc_quat_to_euler(&x_hat[6], &r0, &p0, &yaw0);
    (void)r0; (void)p0;

    /* Common prefix k=0..H_sf: step 0 uses u0; steps 1..H_sf-1 use feedforward U_nom + stabilizing PD around X_ref */
    for (i = 0; i < CCMPC_NX; ++i) X_try[0][i] = x_hat[i];
    quad_rk4_step(X_try[0], u0, CCMPC_MPC_DT, X_try[1]);
    for (k = 1; k < H_sf; ++k) {
        double uk[CCMPC_NU];
        compute_ff_pd_track_step(X_try[k], X_ref[k], U_nom[k], uk);
        quad_rk4_step(X_try[k], uk, CCMPC_MPC_DT, X_try[k + 1]);
    }

    /* Test backup continuations from X_try[H_sf] over k = H_sf..19:
       bk=0: feedforward+PD tracking of X_ref (exact reproduction of NMPC when u0==u_nmpc)
       bk=1..6: braking / dynamic-obstacle escape maneuvers */
    for (bk = 0; bk < 7; ++bk) {
        double sd, sp, me, mdw, sc;
        int wok, dfeas;
        if (only_bk_idx >= 0 && bk != 0 && bk != (only_bk_idx + 1)) continue;
        for (k = H_sf; k < CCMPC_HORIZON; ++k) {
            double uk[CCMPC_NU];
            if (bk == 0) {
                compute_ff_pd_track_step(X_try[k], X_ref[k], U_nom[k], uk);
            } else {
                compute_vel_escape_step(X_try[k], v_cands[bk - 1], yaw0, uk);
            }
            quad_rk4_step(X_try[k], uk, CCMPC_MPC_DT, X_try[k + 1]);
        }
        eval_traj_direct_feas(
            X_try, hctx, 1, CCMPC_HORIZON, d_min, d_max_eff, eps_cap, 1,
            NULL, &sd, &sp, &me, &mdw, NULL, &wok, &dfeas
        );
        sc = sp + 5.0 * me + (sd > eps_cap ? 10.0 * (sd - eps_cap) : 0.0)
             + (wok ? 0.0 : 50.0) + (mdw < 1.0 ? 20.0 * (1.0 - mdw) : 0.0);
        if (dfeas) {
            any_feas = 1;
            best_sc = sc;
            best_sd = sd;
            best_sp = sp;
            best_me = me;
            if (X_best_out) memcpy(X_best_out, X_try, sizeof(X_try));
            break; /* Certified full-horizon feasibility found! */
        }
        if (sc < best_sc) {
            best_sc = sc;
            best_sd = sd;
            best_sp = sp;
            best_me = me;
            if (X_best_out) memcpy(X_best_out, X_try, sizeof(X_try));
        }
    }

    if (best_sum_dreq_out) *best_sum_dreq_out = best_sd;
    if (best_sum_p_out) *best_sum_p_out = best_sp;
    if (best_max_exc_out) *best_max_exc_out = best_me;
    if (best_score_out) *best_score_out = best_sc;
    return any_feas;
}

/* Largest risk one pair may carry in the acceptance test. The test itself is p_i <= cap for all i and
 * sum_i max(d_min, p_i) <= eps; with cap = eps/n the sum is implied. */
static double filter_cell_cap(const CcmpcNmpcState *st, int n_act, double d_max, double eps_cap) {
    int share = (st->filter_test == CCMPC_FILTER_TEST_SHARE) ||
                (st->filter_test == CCMPC_FILTER_TEST_NATIVE && st->risk_mode == CCMPC_RISK_MODE_UNIFORM);
    if (share && n_act > 0) return eps_cap / (double)n_act;
    if (st->delta_max_override > 0.0 &&
        (st->risk_mode == CCMPC_RISK_MODE_OPTIMIZED || st->risk_mode == CCMPC_RISK_MODE_SUM ||
         st->filter_test == CCMPC_FILTER_TEST_SUM)) {
        return ccmpc_clamp(st->delta_max_override, 0.0, eps_cap < 0.49 ? eps_cap : 0.49);
    }
    return d_max;
}

/* Apply both acceptance tests to the returned plan, whatever test the filter uses. */
static void record_plan_tests(CcmpcNmpcState *st, const CcmpcHorizonContext *hctx,
                              const double X[CCMPC_STEPS][CCMPC_NX], int n_act, double d_min, double eps_cap) {
    double exc = 0.0;
    double cap = (st->delta_max_override > 0.0) ? st->delta_max_override : CCMPC_DELTA_MAX;
    if (cap > eps_cap) cap = eps_cap;
    st->plan_n_act = n_act;
    eval_traj_direct_feas(X, hctx, 1, CCMPC_HORIZON, d_min, cap, eps_cap, 1,
                          NULL, NULL, &st->plan_sum_p, NULL, NULL, NULL, NULL, &st->plan_ok_sum);
    eval_traj_direct_feas(X, hctx, 1, CCMPC_HORIZON, d_min, (n_act > 0) ? eps_cap / (double)n_act : cap, eps_cap, 1,
                          NULL, NULL, NULL, NULL, NULL, NULL, NULL, &st->plan_ok_share);
    eval_traj_direct_feas(X, hctx, 1, CCMPC_HORIZON, 0.0, 0.0, eps_cap, 1,
                          NULL, NULL, NULL, &exc, NULL, NULL, NULL, NULL);
    st->plan_max_p = exc;
}

static void psf_enforce_safety(
    CcmpcNmpcState *st,
    const CcmpcHorizonContext *hctx,
    const double x_hat[CCMPC_NX],
    const double u_nmpc[CCMPC_NU],
    double u_cmd[CCMPC_NU],
    double x_ref_next[CCMPC_NX],
    double *sum_actual_risk_io,
    int *is_safe_io
) {
    double X_ref[CCMPC_STEPS][CCMPC_NX], X_best[CCMPC_STEPS][CCMPC_NX], X_try[CCMPC_STEPS][CCMPC_NX];
    double v_cands[6][3];
    double rep[3] = {0.0, 0.0, 0.0}, rep_n;
    int act_k[CCMPC_HORIZON * CCMPC_K_SLOTS], act_s[CCMPC_HORIZON * CCMPC_K_SLOTS];
    int n_act, k, s, j, c_idx;
    double d_min, d_max, eps_cap, d_max_eff;
    double sd, sp, me, sc;
    double best_u0[CCMPC_NU], best_sd = 0.0, best_sp = 0.0, best_me = 1.0, best_sc = 1.0e18;
    int H_sf = st->psf_horizon_steps;
    double r0, p0, yaw0;

    n_act = build_active_cell_list(hctx, act_k, act_s);
    get_delta_bounds(n_act, &d_min, &d_max, &eps_cap);
    d_max_eff = filter_cell_cap(st, n_act, d_max, eps_cap);

    /* Nominal reference trajectory from NMPC solution */
    roll_trajectory(x_hat, st->U_prev, CCMPC_MPC_DT, X_ref);

    /* Build 6 dynamic-obstacle backup velocity targets (brake-to-hover first for smooth slowing) */
    for (s = 0; s < CCMPC_K_SLOTS; ++s) {
        if (!hctx->slot_active[s]) continue;
        for (k = 1; k <= 6; ++k) {
            double y[3], dw;
            compute_whitened_dist(x_hat, hctx->slot_pred[s][k], hctx->slot_s_mat[s], y, &dw);
            if (dw < 2.2) {
                double w = 1.0 / (dw * dw + 0.05);
                rep[0] += w * (x_hat[0] - hctx->slot_pred[s][k][0]);
                rep[1] += w * (x_hat[1] - hctx->slot_pred[s][k][1]);
                rep[2] += w * (x_hat[2] - hctx->slot_pred[s][k][2]);
            }
        }
    }
    rep_n = ccmpc_norm3(rep);
    if (rep_n > 1.0e-6) {
        rep[0] = 0.85 * rep[0] / rep_n;
        rep[1] = 0.85 * rep[1] / rep_n;
        rep[2] = 0.55 * rep[2] / rep_n;
    } else {
        rep[0] = 0.0; rep[1] = -0.50; rep[2] = 0.0;
    }
    v_cands[0][0] =  0.0;   v_cands[0][1] =  0.0;   v_cands[0][2] =  0.0;   /* brake-to-hover */
    v_cands[1][0] = rep[0]; v_cands[1][1] = rep[1]; v_cands[1][2] = rep[2]; /* dynamic-repulse */
    v_cands[2][0] = -0.80;  v_cands[2][1] = -0.15;  v_cands[2][2] =  0.0;   /* evade-left */
    v_cands[3][0] =  0.80;  v_cands[3][1] = -0.15;  v_cands[3][2] =  0.0;   /* evade-right */
    v_cands[4][0] =  0.0;   v_cands[4][1] = -0.75;  v_cands[4][2] =  0.0;   /* retreat-back */
    v_cands[5][0] =  0.0;   v_cands[5][1] = -0.15;  v_cands[5][2] =  0.55;  /* climb-up */

    /* Stage 1: Certify post-SMC u_cmd directly (zero intervention) */
    if (psf_certify_u0(x_hat, u_cmd, st->U_prev, X_ref, hctx, H_sf, v_cands, -1,
                       d_min, d_max_eff, eps_cap, X_best, &sd, &sp, &me, &sc)) {
        st->diag_post_smc_cv = me;
        st->diag_post_smc_sump = sp;
        st->diag_post_fb_cv = 0.0;
        st->diag_final_cv = me;
        st->diag_final_sump = sp;
        st->diag_gate_action = 0;
        st->last_max_indiv_cc_res = me;
        st->last_agg_risk_viol = (sp > CCMPC_TOTAL_EPS) ? (sp - CCMPC_TOTAL_EPS) : 0.0;
        st->last_budget_viol = (sd > CCMPC_TOTAL_EPS) ? (sd - CCMPC_TOTAL_EPS) : 0.0;
        st->last_fallback_active = 0;
        if (sum_actual_risk_io) *sum_actual_risk_io = sp;
        if (is_safe_io) *is_safe_io = 1;
        return;
    }
    st->diag_post_smc_cv = me;
    st->diag_post_smc_sump = sp;
    best_sc = sc; best_sd = sd; best_sp = sp; best_me = me;
    for (j = 0; j < CCMPC_NU; ++j) best_u0[j] = u_cmd[j];

    /* Stage 2: Minimum-intervention blend u(alpha) = (1-alpha)*u_cmd + alpha*u_nmpc */
    {
        static const double alphas[4] = {0.25, 0.50, 0.75, 1.00};
        int ai;
        for (ai = 0; ai < 4; ++ai) {
            double u_try[CCMPC_NU];
            double a = alphas[ai];
            for (j = 0; j < CCMPC_NU; ++j) u_try[j] = (1.0 - a) * u_cmd[j] + a * u_nmpc[j];
            if (psf_certify_u0(x_hat, u_try, st->U_prev, X_ref, hctx, H_sf, v_cands, -1,
                               d_min, d_max_eff, eps_cap, X_try, &sd, &sp, &me, &sc)) {
                for (j = 0; j < CCMPC_NU; ++j) u_cmd[j] = u_try[j];
                for (k = 0; k < CCMPC_NX; ++k) x_ref_next[k] = X_try[1][k];
                st->diag_post_fb_cv = me;
                st->diag_final_cv = me;
                st->diag_final_sump = sp;
                st->diag_gate_action = 1;
                st->last_max_indiv_cc_res = me;
                st->last_agg_risk_viol = (sp > CCMPC_TOTAL_EPS) ? (sp - CCMPC_TOTAL_EPS) : 0.0;
                st->last_budget_viol = (sd > CCMPC_TOTAL_EPS) ? (sd - CCMPC_TOTAL_EPS) : 0.0;
                st->last_fallback_active = 1;
                if (sum_actual_risk_io) *sum_actual_risk_io = sp;
                if (is_safe_io) *is_safe_io = 1;
                return;
            }
            if (sc < best_sc) {
                best_sc = sc; best_sd = sd; best_sp = sp; best_me = me;
                for (j = 0; j < CCMPC_NU; ++j) best_u0[j] = u_try[j];
                memcpy(X_best, X_try, sizeof(X_try));
            }
        }
    }

    /* Stage 3: Minimum-intervention blend u(beta) = (1-beta)*u_nmpc + beta*u_bk^(c) */
    ccmpc_quat_to_euler(&x_hat[6], &r0, &p0, &yaw0);
    (void)r0; (void)p0;
    {
        static const double betas[4] = {0.25, 0.50, 0.75, 1.00};
        int bi;
        double u_bk_arr[6][CCMPC_NU];
        for (c_idx = 0; c_idx < 6; ++c_idx) {
            compute_vel_escape_step(x_hat, v_cands[c_idx], yaw0, u_bk_arr[c_idx]);
        }
        for (bi = 0; bi < 4; ++bi) {
            double b = betas[bi];
            int found_at_beta = 0;
            double best_dev = 1.0e18;
            double win_u0[CCMPC_NU], win_x1[CCMPC_NX];
            double win_sd = 0.0, win_sp = 0.0, win_me = 0.0;
            for (c_idx = 0; c_idx < 6; ++c_idx) {
                double u_try[CCMPC_NU];
                for (j = 0; j < CCMPC_NU; ++j) {
                    u_try[j] = (1.0 - b) * u_nmpc[j] + b * u_bk_arr[c_idx][j];
                }
                if (psf_certify_u0(x_hat, u_try, st->U_prev, X_ref, hctx, H_sf, v_cands, c_idx,
                                   d_min, d_max_eff, eps_cap, X_try, &sd, &sp, &me, &sc)) {
                    double du0 = (u_try[0] - u_cmd[0]) * 10.0;
                    double du1 = (u_try[1] - u_cmd[1]) * 500.0;
                    double du2 = (u_try[2] - u_cmd[2]) * 500.0;
                    double du3 = (u_try[3] - u_cmd[3]) * 200.0;
                    double dev = du0*du0 + du1*du1 + du2*du2 + du3*du3;
                    if (!found_at_beta || dev < best_dev) {
                        found_at_beta = 1;
                        best_dev = dev;
                        win_sd = sd; win_sp = sp; win_me = me;
                        for (j = 0; j < CCMPC_NU; ++j) win_u0[j] = u_try[j];
                        for (k = 0; k < CCMPC_NX; ++k) win_x1[k] = X_try[1][k];
                    }
                } else if (sc < best_sc) {
                    best_sc = sc; best_sd = sd; best_sp = sp; best_me = me;
                    for (j = 0; j < CCMPC_NU; ++j) best_u0[j] = u_try[j];
                    memcpy(X_best, X_try, sizeof(X_try));
                }
            }
            if (found_at_beta) {
                for (j = 0; j < CCMPC_NU; ++j) u_cmd[j] = win_u0[j];
                for (k = 0; k < CCMPC_NX; ++k) x_ref_next[k] = win_x1[k];
                st->diag_post_fb_cv = win_me;
                st->diag_final_cv = win_me;
                st->diag_final_sump = win_sp;
                st->diag_gate_action = 2;
                st->last_max_indiv_cc_res = win_me;
                st->last_agg_risk_viol = (win_sp > CCMPC_TOTAL_EPS) ? (win_sp - CCMPC_TOTAL_EPS) : 0.0;
                st->last_budget_viol = (win_sd > CCMPC_TOTAL_EPS) ? (win_sd - CCMPC_TOTAL_EPS) : 0.0;
                st->last_fallback_active = 1;
                if (sum_actual_risk_io) *sum_actual_risk_io = win_sp;
                if (is_safe_io) *is_safe_io = 1;
                return;
            }
        }
    }

    /* Stage 4: Emergency Safety Fallback (identical policy for OPT and UNI).
       Prioritize continuous physical collision avoidance (walls + dynamic obstacles)
       rather than binary wall_ok or risk-only score; strictly mark UNSAFE (gate_action=3, is_safe=0). */
    {
        double b_cor[6];
        double emerg_v[7][3];
        double best_phys_score = 1.0e18;
        int e_idx;
        env_get_corridor_bounds(b_cor);

        for (c_idx = 0; c_idx < 6; ++c_idx) {
            emerg_v[c_idx][0] = v_cands[c_idx][0];
            emerg_v[c_idx][1] = v_cands[c_idx][1];
            emerg_v[c_idx][2] = v_cands[c_idx][2];
        }
        /* Candidate 6: active center-return + gentle retreat (pulls away from walls/floor/ceiling) */
        emerg_v[6][0] = ccmpc_clamp(-1.2 * x_hat[0], -0.90, 0.90);
        emerg_v[6][1] = -0.25;
        emerg_v[6][2] = ccmpc_clamp(1.2 * (1.25 - x_hat[2]), -0.60, 0.60);

        /* Evaluate 8 pure emergency candidates: 0..6 velocity escapes + 7 nominal u_nmpc */
        for (e_idx = 0; e_idx < 8; ++e_idx) {
            double X_em[CCMPC_STEPS][CCMPC_NX];
            double u0_em[CCMPC_NU];
            double sd_em, sp_em, me_em;
            double phys_score = 0.0;
            int i_x;

            for (i_x = 0; i_x < CCMPC_NX; ++i_x) X_em[0][i_x] = x_hat[i_x];
            if (e_idx < 7) {
                for (k = 0; k < CCMPC_HORIZON; ++k) {
                    double uk[CCMPC_NU];
                    compute_vel_escape_step(X_em[k], emerg_v[e_idx], yaw0, uk);
                    if (k == 0) {
                        for (j = 0; j < CCMPC_NU; ++j) u0_em[j] = uk[j];
                    }
                    quad_rk4_step(X_em[k], uk, CCMPC_MPC_DT, X_em[k + 1]);
                }
            } else {
                for (j = 0; j < CCMPC_NU; ++j) u0_em[j] = u_nmpc[j];
                memcpy(X_em, X_ref, sizeof(X_em));
            }

            /* Continuous physical clearance cost (3x weight on near-term k=1..8) */
            for (k = 1; k <= CCMPC_HORIZON; ++k) {
                double w_near = (k <= 8) ? 3.0 : 1.0;
                double w_clr = X_em[k][0] - b_cor[0] - CCMPC_DRONE_R;
                double t_clr;
                t_clr = b_cor[1] - X_em[k][0] - CCMPC_DRONE_R; if (t_clr < w_clr) w_clr = t_clr;
                t_clr = X_em[k][1] - b_cor[2] - CCMPC_DRONE_R; if (t_clr < w_clr) w_clr = t_clr;
                t_clr = b_cor[3] - X_em[k][1] - CCMPC_DRONE_R; if (t_clr < w_clr) w_clr = t_clr;
                t_clr = X_em[k][2] - b_cor[4] - CCMPC_DRONE_R; if (t_clr < w_clr) w_clr = t_clr;
                t_clr = b_cor[5] - X_em[k][2] - CCMPC_DRONE_R; if (t_clr < w_clr) w_clr = t_clr;

                if (w_clr < 0.22) {
                    double d_w = 0.22 - w_clr;
                    phys_score += w_near * (120.0 * d_w * d_w + (w_clr < 0.0 ? 2000.0 * (-w_clr) : 0.0));
                }
                for (s = 0; s < CCMPC_K_SLOTS; ++s) {
                    double y_o[3], dw_o;
                    if (!hctx->slot_active[s]) continue;
                    compute_whitened_dist(X_em[k], hctx->slot_pred[s][k], hctx->slot_s_mat[s], y_o, &dw_o);
                    if (dw_o < 1.30) {
                        double d_o = 1.30 - dw_o;
                        phys_score += w_near * (120.0 * d_o * d_o + (dw_o < 1.0 ? 2000.0 * (1.0 - dw_o) : 0.0));
                    }
                }
            }

            eval_traj_direct_feas(
                X_em, hctx, 1, CCMPC_HORIZON, d_min, d_max_eff, eps_cap, 1,
                NULL, &sd_em, &sp_em, &me_em, NULL, NULL, NULL, NULL
            );
            phys_score += 2.0 * sp_em + 5.0 * me_em;

            if (phys_score < best_phys_score) {
                best_phys_score = phys_score;
                best_sd = sd_em;
                best_sp = sp_em;
                best_me = me_em;
                for (j = 0; j < CCMPC_NU; ++j) best_u0[j] = u0_em[j];
                memcpy(X_best, X_em, sizeof(X_em));
            }
        }
    }
    for (j = 0; j < CCMPC_NU; ++j) u_cmd[j] = best_u0[j];
    for (k = 0; k < CCMPC_NX; ++k) x_ref_next[k] = X_best[1][k];
    st->diag_post_fb_cv = best_me;
    st->diag_final_cv = best_me;
    st->diag_final_sump = best_sp;
    st->diag_gate_action = 3;
    st->last_max_indiv_cc_res = best_me;
    st->last_agg_risk_viol = (best_sp > CCMPC_TOTAL_EPS) ? (best_sp - CCMPC_TOTAL_EPS) : 0.0;
    st->last_budget_viol = (best_sd > CCMPC_TOTAL_EPS) ? (best_sd - CCMPC_TOTAL_EPS) : 0.0;
    st->last_fallback_active = 1;
    if (sum_actual_risk_io) *sum_actual_risk_io = best_sp;
    if (is_safe_io) *is_safe_io = 0;
}

void joint_nmpc_enforce_post_smc_feasibility(
    CcmpcNmpcState *st,
    const CcmpcHorizonContext *hctx,
    const double x_hat[CCMPC_NX],
    const double u_nmpc[CCMPC_NU],
    double u_cmd[CCMPC_NU],
    double x_ref_next[CCMPC_NX],
    double *sum_actual_risk_io,
    int *is_safe_io
) {
    double U_eval[CCMPC_HORIZON][CCMPC_NU], X_eval[CCMPC_STEPS][CCMPC_NX];
    double delta_eval[CCMPC_HORIZON][CCMPC_K_SLOTS];
    int act_k[CCMPC_HORIZON * CCMPC_K_SLOTS], act_s[CCMPC_HORIZON * CCMPC_K_SLOTS];
    int n_act, k, s, j, c_idx;
    double d_min, d_max, eps_cap;
    double sum_d, sum_p, max_cv, min_dw;
    int wall_ok, feas_ok;
    int risk_mode;

    if (!st || !hctx) return;
    sync_ablation_from_state(st);
    if (st->psf_horizon_steps > 0) {
        psf_enforce_safety(st, hctx, x_hat, u_nmpc, u_cmd, x_ref_next, sum_actual_risk_io, is_safe_io);
        return;
    }
    risk_mode = st->risk_mode;

    n_act = build_active_cell_list(hctx, act_k, act_s);
    get_delta_bounds(n_act, &d_min, &d_max, &eps_cap);
    if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && st->delta_max_override > 0.0) {
        d_max = ccmpc_clamp(st->delta_max_override, d_min, eps_cap < 0.49 ? eps_cap : 0.49);
    }

    /* 1. Evaluate post-SMC command u_cmd with tail U_prev[1..N-1] */
    memcpy(U_eval, st->U_prev, sizeof(U_eval));
    for (j = 0; j < CCMPC_NU; ++j) U_eval[0][j] = u_cmd[j];
    roll_trajectory(x_hat, U_eval, CCMPC_MPC_DT, X_eval);

    /* Phase-1 diagnostics: direct allocation feasibility (seed & true normal) for post-SMC & pre-SMC */
    {
        double d_max_eff = (risk_mode == CCMPC_RISK_MODE_UNIFORM && n_act > 0)
                           ? (eps_cap / (double)n_act) : d_max;
        double srel_smc = 0.0, srel_nmpc = 0.0;
        double X_nmpc_diag[CCMPC_STEPS][CCMPC_NX];
        double U_nmpc_diag[CCMPC_HORIZON][CCMPC_NU];

        eval_traj_direct_feas(X_eval, hctx, 1, CCMPC_HORIZON, d_min, d_max_eff, eps_cap, 0,
                              st->diag_step_viol_smc, NULL, NULL, NULL, NULL, NULL, NULL,
                              &st->diag_direct_feas_smc);
        eval_traj_direct_feas(X_eval, hctx, 1, CCMPC_HORIZON, d_min, d_max_eff, eps_cap, 1,
                              NULL, NULL, NULL, NULL, NULL, &srel_smc, NULL,
                              &st->diag_direct_feas_smc_tn);

        memcpy(U_nmpc_diag, st->U_prev, sizeof(U_nmpc_diag));
        for (j = 0; j < CCMPC_NU; ++j) U_nmpc_diag[0][j] = u_nmpc[j];
        roll_trajectory(x_hat, U_nmpc_diag, CCMPC_MPC_DT, X_nmpc_diag);
        eval_traj_direct_feas(X_nmpc_diag, hctx, 1, CCMPC_HORIZON, d_min, d_max_eff, eps_cap, 0,
                              st->diag_step_viol_nmpc, NULL, NULL, NULL, NULL, NULL, NULL,
                              &st->diag_direct_feas_nmpc);
        eval_traj_direct_feas(X_nmpc_diag, hctx, 1, CCMPC_HORIZON, d_min, d_max_eff, eps_cap, 1,
                              NULL, NULL, NULL, NULL, NULL, &srel_nmpc, NULL,
                              &st->diag_direct_feas_nmpc_tn);
        st->diag_sigma_rel_diff_max = (srel_smc > srel_nmpc) ? srel_smc : srel_nmpc;
    }

    memcpy(delta_eval, st->delta_prev, sizeof(delta_eval));
    if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && n_act > 0) {
        double nu_ev = st->last_kkt_nu;
        solve_delta_kkt_exact(X_eval, hctx, act_k, act_s, n_act, d_min, d_max, eps_cap, delta_eval, NULL, &nu_ev, NULL);
    }
    eval_traj_feasibility(X_eval, hctx, delta_eval, &sum_d, &sum_p, &max_cv, &min_dw, &wall_ok);
    st->diag_post_smc_cv = max_cv;
    st->diag_post_smc_sump = sum_p;
    feas_ok = wall_ok && (sum_d <= CCMPC_TOTAL_EPS + 1.0e-7) &&
              (sum_p <= CCMPC_TOTAL_EPS + 5.0e-4) && (max_cv <= 5.0e-4) && (min_dw >= 1.0);

    if (feas_ok) {
        st->last_max_indiv_cc_res = max_cv;
        st->last_agg_risk_viol = (sum_p > CCMPC_TOTAL_EPS) ? (sum_p - CCMPC_TOTAL_EPS) : 0.0;
        st->last_budget_viol = (sum_d > CCMPC_TOTAL_EPS) ? (sum_d - CCMPC_TOTAL_EPS) : 0.0;
        st->last_fallback_active = 0;
        st->diag_post_fb_cv = 0.0;
        st->diag_final_cv = max_cv;
        st->diag_final_sump = sum_p;
        st->diag_gate_action = 0;
        if (sum_actual_risk_io) *sum_actual_risk_io = sum_p;
        if (is_safe_io) *is_safe_io = 1;
        return;
    }

    /* 2. Check if pre-SMC u_nmpc is hard-feasible (reject unsafe SMC perturbation) */
    for (j = 0; j < CCMPC_NU; ++j) U_eval[0][j] = u_nmpc[j];
    roll_trajectory(x_hat, U_eval, CCMPC_MPC_DT, X_eval);
    memcpy(delta_eval, st->delta_prev, sizeof(delta_eval));
    if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && n_act > 0) {
        double nu_ev = st->last_kkt_nu;
        solve_delta_kkt_exact(X_eval, hctx, act_k, act_s, n_act, d_min, d_max, eps_cap, delta_eval, NULL, &nu_ev, NULL);
    }
    eval_traj_feasibility(X_eval, hctx, delta_eval, &sum_d, &sum_p, &max_cv, &min_dw, &wall_ok);
    feas_ok = wall_ok && (sum_d <= CCMPC_TOTAL_EPS + 1.0e-7) &&
              (sum_p <= CCMPC_TOTAL_EPS + 5.0e-4) && (max_cv <= 5.0e-4) && (min_dw >= 1.0);

    if (feas_ok) {
        for (j = 0; j < CCMPC_NU; ++j) u_cmd[j] = u_nmpc[j];
        for (k = 0; k < CCMPC_NX; ++k) x_ref_next[k] = X_eval[1][k];
        st->last_max_indiv_cc_res = max_cv;
        st->last_agg_risk_viol = (sum_p > CCMPC_TOTAL_EPS) ? (sum_p - CCMPC_TOTAL_EPS) : 0.0;
        st->last_budget_viol = (sum_d > CCMPC_TOTAL_EPS) ? (sum_d - CCMPC_TOTAL_EPS) : 0.0;
        st->last_fallback_active = 1;
        st->diag_post_fb_cv = max_cv;
        st->diag_final_cv = max_cv;
        st->diag_final_sump = sum_p;
        st->diag_gate_action = 1;
        if (sum_actual_risk_io) *sum_actual_risk_io = sum_p;
        if (is_safe_io) *is_safe_io = 1;
        return;
    }

    /* 3. Verified Dynamic-Obstacle Escape Fallback (6 maneuver candidates evaluated on predicted dynamic obstacles) */
    {
        double best_score = 1.0e18;
        int best_feas = 0;
        double best_u0[CCMPC_NU], best_x1[CCMPC_NX];
        double best_sum_d = sum_d, best_sum_p = sum_p, best_max_cv = max_cv;
        double rep[3] = {0.0, 0.0, 0.0}, rep_n;
        double v_cands[6][3];

        /* Initialize best with pre-SMC u_nmpc */
        for (j = 0; j < CCMPC_NU; ++j) best_u0[j] = u_nmpc[j];
        for (k = 0; k < CCMPC_NX; ++k) best_x1[k] = X_eval[1][k];
        best_score = sum_p + 5.0 * max_cv + (wall_ok ? 0.0 : 50.0) + (min_dw < 1.0 ? 20.0 * (1.0 - min_dw) : 0.0);

        /* Compute dynamic-obstacle repulsion direction over near horizon k=1..6 */
        for (s = 0; s < CCMPC_K_SLOTS; ++s) {
            if (!hctx->slot_active[s]) continue;
            for (k = 1; k <= 6; ++k) {
                double y[3], dw;
                compute_whitened_dist(x_hat, hctx->slot_pred[s][k], hctx->slot_s_mat[s], y, &dw);
                if (dw < 2.2) {
                    double w = 1.0 / (dw * dw + 0.05);
                    rep[0] += w * (x_hat[0] - hctx->slot_pred[s][k][0]);
                    rep[1] += w * (x_hat[1] - hctx->slot_pred[s][k][1]);
                    rep[2] += w * (x_hat[2] - hctx->slot_pred[s][k][2]);
                }
            }
        }
        rep_n = ccmpc_norm3(rep);
        if (rep_n > 1.0e-6) {
            rep[0] = 0.85 * rep[0] / rep_n;
            rep[1] = 0.85 * rep[1] / rep_n;
            rep[2] = 0.55 * rep[2] / rep_n;
        } else {
            rep[0] = 0.0; rep[1] = -0.50; rep[2] = 0.0;
        }

        /* 6 candidates: dynamic-repulse, brake-to-zero, evade-left, evade-right, retreat-back, climb-up */
        v_cands[0][0] = rep[0]; v_cands[0][1] = rep[1]; v_cands[0][2] = rep[2];
        v_cands[1][0] =  0.0;   v_cands[1][1] =  0.0;   v_cands[1][2] =  0.0;
        v_cands[2][0] = -0.80;  v_cands[2][1] = -0.15;  v_cands[2][2] =  0.0;
        v_cands[3][0] =  0.80;  v_cands[3][1] = -0.15;  v_cands[3][2] =  0.0;
        v_cands[4][0] =  0.0;   v_cands[4][1] = -0.75;  v_cands[4][2] =  0.0;
        v_cands[5][0] =  0.0;   v_cands[5][1] = -0.15;  v_cands[5][2] =  0.55;

        for (c_idx = 0; c_idx < 6; ++c_idx) {
            double c_sd, c_sp, c_mcv, c_mdw, c_score;
            int c_wok, c_feas;
            build_escape_candidate_U(x_hat, v_cands[c_idx], U_eval);
            roll_trajectory(x_hat, U_eval, CCMPC_MPC_DT, X_eval);
            memcpy(delta_eval, st->delta_prev, sizeof(delta_eval));
            if (risk_mode == CCMPC_RISK_MODE_OPTIMIZED && n_act > 0) {
                double nu_ev = 0.0;
                solve_delta_kkt_exact(X_eval, hctx, act_k, act_s, n_act, d_min, d_max, eps_cap, delta_eval, NULL, &nu_ev, NULL);
            }
            eval_traj_feasibility(X_eval, hctx, delta_eval, &c_sd, &c_sp, &c_mcv, &c_mdw, &c_wok);
            c_feas = c_wok && (c_sd <= CCMPC_TOTAL_EPS + 1.0e-7) &&
                     (c_sp <= CCMPC_TOTAL_EPS + 5.0e-4) && (c_mcv <= 5.0e-4) && (c_mdw >= 1.0);
            c_score = c_sp + 5.0 * c_mcv + (c_wok ? 0.0 : 50.0) + (c_mdw < 1.0 ? 20.0 * (1.0 - c_mdw) : 0.0);

            if ((c_feas && !best_feas) || (c_feas == best_feas && c_score < best_score)) {
                best_feas = c_feas;
                best_score = c_score;
                best_sum_d = c_sd;
                best_sum_p = c_sp;
                best_max_cv = c_mcv;
                for (j = 0; j < CCMPC_NU; ++j) best_u0[j] = U_eval[0][j];
                for (k = 0; k < CCMPC_NX; ++k) best_x1[k] = X_eval[1][k];
            }
        }

        for (j = 0; j < CCMPC_NU; ++j) u_cmd[j] = best_u0[j];
        for (k = 0; k < CCMPC_NX; ++k) x_ref_next[k] = best_x1[k];
        st->last_max_indiv_cc_res = best_max_cv;
        st->last_agg_risk_viol = (best_sum_p > CCMPC_TOTAL_EPS) ? (best_sum_p - CCMPC_TOTAL_EPS) : 0.0;
        st->last_budget_viol = (best_sum_d > CCMPC_TOTAL_EPS) ? (best_sum_d - CCMPC_TOTAL_EPS) : 0.0;
        st->last_fallback_active = 1;
        st->diag_post_fb_cv = best_max_cv;
        st->diag_final_cv = best_max_cv;
        st->diag_final_sump = best_sum_p;
        st->diag_gate_action = best_feas ? 2 : 3;
        if (sum_actual_risk_io) *sum_actual_risk_io = best_sum_p;
        if (is_safe_io) *is_safe_io = best_feas ? 1 : 0;
    }
}
