/* Adjoint gradient of the augmented Lagrangian vs central differences, for OPTIMIZED, UNIFORM and SUM,
 * on states met in closed loop. Includes the solver source to reach its static functions. Exit code 0 = pass. */
#include "../../src/joint_nmpc.c"
#include <stdio.h>

int main(void) {
    static CcmpcStepOutput out;
    static double X[CCMPC_STEPS][CCMPC_NX], U[CCMPC_HORIZON][CCMPC_NU], z[CCMPC_HORIZON][CCMPC_K_SLOTS];
    static double d[CCMPC_HORIZON][CCMPC_K_SLOTS], fov[CCMPC_HORIZON][5][3], qt[CCMPC_STEPS][4];
    static double gU[CCMPC_HORIZON][CCMPC_NU], gd[CCMPC_HORIZON][CCMPC_K_SLOTS], hd[CCMPC_HORIZON][CCMPC_K_SLOTS];
    const double h_u[4] = {1e-6, 1e-9, 1e-9, 1e-9};
    const int modes[3] = {CCMPC_RISK_MODE_OPTIMIZED, CCMPC_RISK_MODE_UNIFORM, CCMPC_RISK_MODE_SUM};
    double worst = 0.0;
    int m, step, k, j, i, n_checked = 0, n_sum_active = 0;
    ccmpc_set_scenario(1);
    for (m = 0; m < 3; ++m) {
        CcmpcController *c = ccmpc_create();
        double x[CCMPC_NX], obs[CCMPC_N_OBS][3], mode_worst = 0.0;
        ccmpc_set_risk_mode(c, modes[m]);
        ccmpc_set_delta_max(c, 0.005);
        ccmpc_set_ablation(c, 1, 0, 1, 1, 0, -1.0);
        ccmpc_set_al_feas(c, 1, 1);
        ccmpc_set_psf_horizon(c, 3);
        memcpy(x, c->x_start, sizeof(x));
        for (step = 0; step < 400; ++step) {
            double xn[CCMPC_NX];
            ccmpc_get_obs_pos(step * CCMPC_MPC_DT, &obs[0][0]);
            ccmpc_step(c, x, &obs[0][0], &out);
            if (step % 20 == 19) {
                int ak[CCMPC_HORIZON * CCMPC_K_SLOTS], as[CCMPC_HORIZON * CCMPC_K_SLOTS], dyn[CCMPC_K_SLOTS];
                int n = build_active_cell_list(&c->horizon, ak, as);
                double num = 0.0, den = 0.0, rel;
                sync_ablation_from_state(&c->nmpc);
                g_abl.al_rho = 4.0e5;
                g_abl.sum_rho = 0.0;
                g_abl.sum_lambda = 0.0;
                memset(d, 0, sizeof(d));
                for (i = 0; i < n; ++i) {
                    d[ak[i]][as[i]] = (modes[m] == CCMPC_RISK_MODE_SUM) ? 0.005 : CCMPC_TOTAL_EPS / n;
                    g_abl.al_lambda[ak[i]][as[i]] = (i % 3) ? 0.0 : 150.0;
                }
                if (modes[m] == CCMPC_RISK_MODE_SUM) { g_abl.sum_rho = 4.0e5 / n; g_abl.sum_lambda = 300.0; }
                compute_z_req_matrix(&c->horizon, d, z);
                for (j = 0; j < CCMPC_K_SLOTS; ++j) dyn[j] = j % 2;
                for (k = 0; k < CCMPC_STEPS; ++k) for (j = 0; j < 4; ++j) qt[k][j] = c->goal_state[3 + j];
                /* fly on without braking: brings risk into the horizon */
                for (k = 0; k < CCMPC_HORIZON; ++k) for (j = 0; j < CCMPC_NU; ++j) U[k][j] = 0.3 * c->nmpc.U_prev[k][j];
                roll_trajectory(x, U, CCMPC_MPC_DT, X);
                build_traj_fov_normals(X, fov);
                if (modes[m] == CCMPC_RISK_MODE_SUM && compute_traj_sum_risk(X, &c->horizon) > CCMPC_TOTAL_EPS) n_sum_active++;
                adj_grad(X, U, d, c->goal_state, &c->horizon, z, qt, fov, dyn, modes[m], gU, gd, hd);
                for (k = 0; k < CCMPC_HORIZON; ++k) for (j = 0; j < CCMPC_NU; ++j) {
                    double u0 = U[k][j], jp, jm, fd, sc = h_u[j] * 1e6;   /* scale channels alike */
                    U[k][j] = u0 + h_u[j]; roll_trajectory(x, U, CCMPC_MPC_DT, X);
                    jp = cost_only(X, U, d, c->goal_state, &c->horizon, z, qt, fov, dyn, modes[m]);
                    U[k][j] = u0 - h_u[j]; roll_trajectory(x, U, CCMPC_MPC_DT, X);
                    jm = cost_only(X, U, d, c->goal_state, &c->horizon, z, qt, fov, dyn, modes[m]);
                    U[k][j] = u0;
                    fd = (jp - jm) / (2.0 * h_u[j]);
                    num += (fd - gU[k][j]) * (fd - gU[k][j]) * sc * sc;
                    den += fd * fd * sc * sc;
                }
                rel = sqrt(num / (den + 1e-12));
                if (rel > mode_worst) mode_worst = rel;
                n_checked++;
            }
            quad_rk4_step(x, out.u_cmd, CCMPC_MPC_DT, xn);
            memcpy(x, xn, sizeof(x));
        }
        printf("mode %d: worst relative gradient error %.2e\n", modes[m], mode_worst);
        if (mode_worst > worst) worst = mode_worst;
        ccmpc_destroy(c);
    }
    printf("plans checked: %d, SUM plans with sum(p) > eps: %d\n", n_checked, n_sum_active);
    return (worst < 1e-3 && n_sum_active > 0) ? 0 : 1;
}
