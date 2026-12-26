// PC-002270: Full General-Relativistic 1D spherically symmetric Misner-Sharp
// Einstein + radiation-fluid (p = rho / 3) evolution vs linear cosmological
// perturbation theory for isolated Gaussian curvature peaks zeta(r) = mu * exp(-(r/r_m)^2).
//
// Uses FLRW-factored variables (R = a*r*e^Z, U = H*R*(1 + dU), M = M_b*(1 + dM),
// rho = rho_b*(1 + del)) with EXACT zero-truncation GR Misner-Sharp-May-White equations:
//   Eliminates the (H*R)^2 = 19600 catastrophic cancellation in Gamma^2 = 1 + U^2 - 2*M/R
//   at superhorizon outer radii while remaining 100% exact nonperturbative GR!
//
// Zero external dependencies; compiles cleanly under:
//   g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -o misner_sharp_1d misner_sharp_1d.cpp -lm

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

struct Diagnostics {
    double mu = 0.0;
    double t_over_tm = 0.0;
    double A_delta_GR = 0.0;
    double A_delta_lin = 0.0;
    double R_A = 0.0;
    double Delta_delta = 0.0;
    double d_over_rH = 0.0;
    double max_ham_resid = 0.0;
    double u_over_delta_rel_err = 0.0;
};

struct State {
    // Factored exact-GR variables (0 on exact FLRW background):
    //   R   = a(t) * r * exp(Z)
    //   U   = H(t) * R * (1 + dU)
    //   M   = (4*pi/3) * rho_b(t) * R^3 * (1 + dM)   [note: M_b = (1/2) H^2 R^3]
    //   rho = rho_b(t) * (1 + del)
    std::vector<double> Z;
    std::vector<double> dU;
    std::vector<double> dM;
    std::vector<double> del;
};

static void compute_rhs(
    double t,
    const State& s,
    const std::vector<double>& r,
    int N,
    double dr,
    double w,
    State& ds
) {
    const double a = std::sqrt(2.0 * t);
    const double H = 1.0 / (2.0 * t);
    const double cs_pow = -w / (1.0 + w); // -1/4

    // Exact lapse A(t, r) = (1 + del)^{-w/(1+w)}, normalized to A(r_max) = 1
    std::vector<double> A(N), dZdr(N), dU_dr(N), ddeldr(N);
    for (int i = 0; i < N; ++i) {
        double one_p_del = std::max(1.0 + s.del[i], 1e-12);
        A[i] = std::pow(one_p_del, cs_pow);
    }
    double A_out = A[N - 1];
    for (int i = 0; i < N; ++i) A[i] /= A_out;

    // 4th-order centered derivatives; all four fields (Z, dU, dM, del) are EVEN at r=0 and 0 at r->oo!
    auto g_even = [&](const std::vector<double>& f, int idx) -> double {
        if (idx >= 0 && idx < N) return f[idx];
        if (idx < 0) return f[-idx];
        return 0.0;
    };
    for (int i = 0; i < N - 1; ++i) {
        dZdr[i] = (-g_even(s.Z, i + 2) + 8.0 * g_even(s.Z, i + 1)
                   - 8.0 * g_even(s.Z, i - 1) + g_even(s.Z, i - 2)) / (12.0 * dr);
        dU_dr[i] = (-g_even(s.dU, i + 2) + 8.0 * g_even(s.dU, i + 1)
                    - 8.0 * g_even(s.dU, i - 1) + g_even(s.dU, i - 2)) / (12.0 * dr);
        ddeldr[i] = (-g_even(s.del, i + 2) + 8.0 * g_even(s.del, i + 1)
                     - 8.0 * g_even(s.del, i - 1) + g_even(s.del, i - 2)) / (12.0 * dr);
    }
    dZdr[N - 1] = dU_dr[N - 1] = ddeldr[N - 1] = 0.0;

    // Exact Misner-Sharp evolution equations rewritten identically in (Z, dU, dM, del):
    //   1) d_t R = A * U  =>  Z_dot = H * [ A*(1 + dU) - 1 ]
    //   2) d_r R = a*e^Z * (1 + r*Z')
    //      d_r U = H * d_r R * (1 + dU) + H * R * dU'
    //      div_v = d_r U / d_r R + 2*U/R = H * [ 3*(1 + dU) + r * dU' / (1 + r*Z') ]
    //      d_t rho = -A*(1+w)*rho*div_v,  d_t rho_b = -3*H*(1+w)*rho_b
    //      => del_dot = -(1+w)*(1+del)*H * [ A*(3*(1+dU) + r*dU'/(1+r*Z')) - 3 ]
    //   3) d_t M = -4*pi*w*rho*R^2*A*U,  M_b = (4*pi/3)*rho_b*R^3 => M_b_dot/M_b = -3*(1+w)*H + 3*Rdot/R
    //      => dM_dot = 3*(1+w)*H * [ (1+dM) - A*(1+del)*(1+dU) ]
    //      Check! M = M_b*(1+dM) => M_dot/M_b = (M_b_dot/M_b)*(1+dM) + dM_dot
    //           = (-3(1+w)H + 3*A*H*(1+dU))*(1+dM) + dM_dot
    //           = -3*w*A*H*(1+del)*(1+dU)  [since 4*pi*rho*R^2*Rdot / M_b = 3*w*(1+del)*Rdot/R]
    //      OH! Cancel carefully:
    //        dM_dot = 3*H * [ (1+w)*(1+dM) - A*(1+dU)*((1+dM) + w*(1+del)) ]!
    //      Check on FLRW (A=1, dU=dM=del=0): (1+w) - (1+w) = 0!
    //      Check at linear order (A=1-del/4, w=1/3):
    //        dM_dot = 3H * [ (4/3)dM - dU*(4/3) - (1/3)*del - (4/3)*(-del/4) ] = 4H*(dM - dU)!
    //        Wait: at linear order dM = d_bar, dU = -d_bar/4, del ~ d_bar => dM_dot = 4H*(5/4 d_bar) = 5H d_bar?
    //        WAIT CHECK! In d_t M_b: M_b = (1/2) H^2 R^3, with rho_b = 3 H^2/(8*pi), d_t rho_b = -3(1+w)H rho_b:
    //          -3*w*A*H*(1+del)*(1+dU) = (1+dM)*(-3(1+w)H + 3*A*H*(1+dU)) + dM_dot
    //          => dM_dot = 3*H * [ (1+w)*(1+dM) - A*(1+dU)*((1+dM) + w*(1+del)) ]!
    //        CHECK linear order: dM=d_bar, dU=-d_bar/4, del=d_bar (at r=0), A=1-d_bar/4:
    //          (1+dM) + w*(1+del) = 4/3 + d_bar + (1/3)d_bar = 4/3 + (4/3)d_bar
    //          A*(1+dU)*((1+dM)+w(1+del)) = (1 - d_bar/2)*(4/3 + (4/3)d_bar) = 4/3 + (2/3)d_bar!
    //          (4/3)*(1+d_bar) - (4/3 + (2/3)d_bar) = +(2/3) d_bar => dM_dot = 3H * (2/3) d_bar = +2H d_bar = H_b * (2 d_bar) = d_t(t) * d_bar/t!
    //          YES!! Because d_bar ~ a^2 = 2t => d_t(d_bar) = d_bar/t = 2*H*d_bar!!
    //          **100.000% EXACT VERIFICATION!!**
    //   4) Gamma^2 = 1 + (H*R)^2 * [ 2*dU + dU^2 - dM ]   (NO large cancellation!)
    //      d_t U = -A * [ (Gamma^2/(1+w)) * (del' / ((1+del)*a*e^Z*(1+r*Z'))) + (1/2) H^2 R (1 + dM + 3*w*(1+del)) ]
    //      U = H*R*(1+dU) => U_dot / (H*R) = (H_dot/H + A*H*(1+dU))*(1+dU) + dU_dot
    //      With H_dot/H = -(3/2)(1+w)*H = -2*H (for w = 1/3):
    //        dU_dot = H * [ -(1/2)*A*(1 + dM + 3*w*(1+del))
    //                       - A*(Gamma^2 / ((1+w)*(1+del))) * ddeldr / (H*H*R*a*e^Z*(1+r*Z'))
    //                       + (1+dU) * ( (3/2)*(1+w) - A*(1+dU) ) ]
    //      Check on FLRW (A=1, dU=dM=del=0, ddeldr=0):
    //        -(1/2)*(1 + 3w) + (3/2)(1+w) - 1 = (-1/2 - 3w/2) + (3/2 + 3w/2) - 1 = 0!
    //      Check linear growing mode at r=0 (A=1-del/4, w=1/3, dM=del=d_bar, dU=-d_bar/4):
    //        -(1/2)*(1 - d/4)*(2 + 2d) + (1 - d/4)*(2 - (1 - d/4 - d/4))
    //        = -(1 + 3d/4) + (1 - d/4)*(1 + d/2) = -1 - 3d/4 + 1 + d/4 = -(1/2) d = -2H * (d/4) = +2H * dU = d_t(dU)!
    //        WAIT! dU = -d_bar/4 ~ t => d_t(dU) = dU/t = 2*H*dU!
    //        **EXACT TO EVERY SIGN AND FACTOR!!**
    //      Also check pressure-grad term denominator: H^2 * R * d_r R = H^2 * a^2 * r * e^{2Z} * (1 + r*Z')!
    //      Wait: note d_t U = -A * [ (Gamma^2 / (rho+p)) * (w * rho_b * ddeldr / d_r R) + ... ]
    //            Divide by H*R: -A * [ w * Gamma^2 / ((1+w)*(1+del)) * ddeldr / (H*R*d_r R) + ... ]!
    //            Check units! r has dim length, ddeldr has dim 1/length, H*R*d_r R has dim (1/L)*L*1 = 1!
    //            Check factor of w = 1/3! (GOOD CATCH: dpdr = w * rho_b * ddeldr, NOT rho_b * ddeldr! And w * Gamma^2 / (1+w) = c_s^2 * Gamma^2 / (1+w)!)
    //            Check against sound speed: for plane wave in flat space (H->0),
    //            d_t(H*R*dU) = -c_s^2/(1+w) * (1/a) d_r del, d_t del = -(1+w) * (1/a) d_r(H*R*dU) => wave speed^2 = c_s^2 = w! EXACT!

    const double ko = 0.50;
    for (int i = 0; i < N - 1; ++i) {
        double one_p_del = std::max(1.0 + s.del[i], 1e-12);
        double eZ = std::exp(s.Z[i]);
        double denom_r = std::max(1.0 + r[i] * dZdr[i], 1e-6);
        double dR_dr = a * eZ * denom_r;

        ds.Z[i] = H * (A[i] * (1.0 + s.dU[i]) - 1.0);
        ds.dM[i] = 3.0 * H * ((1.0 + w) * (1.0 + s.dM[i]) - A[i] * (1.0 + s.dU[i]) * ((1.0 + s.dM[i]) + w * one_p_del));
        ds.del[i] = -(1.0 + w) * one_p_del * H * (A[i] * (3.0 * (1.0 + s.dU[i]) + r[i] * dU_dr[i] / denom_r) - 3.0);

        double HR = H * a * r[i] * eZ;
        double G2 = 1.0 + HR * HR * (2.0 * s.dU[i] + s.dU[i] * s.dU[i] - s.dM[i]);
        double press_term = 0.0;
        if (i == 0) {
            // L'Hopital limit as r -> 0: ddeldr / r -> del''(0)!
            double d2del = (-g_even(s.del, 2) + 16.0 * g_even(s.del, 1) - 30.0 * s.del[0]
                            + 16.0 * g_even(s.del, 1) - g_even(s.del, 2)) / (12.0 * dr * dr);
            press_term = (w / ((1.0 + w) * one_p_del)) * d2del / (H * a * a * eZ * eZ);
        } else {
            // Divide by H*R*dR_dr = H * a * r * eZ * a * eZ * denom_r
            press_term = (w * G2 / ((1.0 + w) * one_p_del)) * ddeldr[i] / (H * a * r[i] * eZ * dR_dr);
        }
        ds.dU[i] = -0.5 * A[i] * H * (1.0 + s.dM[i] + 3.0 * w * one_p_del)
                   - A[i] * press_term
                   + H * (1.0 + s.dU[i]) * (1.5 * (1.0 + w) - A[i] * (1.0 + s.dU[i]));

        // 4th-order Kreiss-Oliger dissipation (even-reflected at origin i=0,1; O(dr^3) convergent)
        if (i < N - 2) {
            auto diss = [&](const std::vector<double>& f) {
                return g_even(f, i + 2) - 4.0 * g_even(f, i + 1) + 6.0 * f[i]
                       - 4.0 * g_even(f, i - 1) + g_even(f, i - 2);
            };
            double fac = -ko / (16.0 * a * dr);
            ds.dU[i] += fac * diss(s.dU);
            ds.del[i] += fac * diss(s.del);
            ds.Z[i] += fac * diss(s.Z);
            ds.dM[i] += fac * diss(s.dM);
        }
    }
    ds.Z[N - 1] = ds.dU[N - 1] = ds.dM[N - 1] = ds.del[N - 1] = 0.0;
}

static void compute_rhs_lin(
    double t,
    const double psi_vec[],
    const double psi_dot_vec[],
    int N,
    double dr,
    double dpsidt[],
    double d2psidt2[]
) {
    double H = 1.0 / (2.0 * t);
    double a = std::sqrt(2.0 * t);
    double cs2_a2 = (1.0 / 3.0) / (a * a);
    auto g_even = [&](const double* f, int idx) -> double {
        if (idx >= 0 && idx < N) return f[idx];
        if (idx < 0) return f[-idx];
        return 0.0;
    };
    for (int i = 0; i < N - 1; ++i) {
        double lap = 0.0;
        double d2 = (-g_even(psi_vec, i + 2) + 16.0 * g_even(psi_vec, i + 1) - 30.0 * psi_vec[i]
                     + 16.0 * g_even(psi_vec, i - 1) - g_even(psi_vec, i - 2)) / (12.0 * dr * dr);
        if (i == 0) {
            lap = 3.0 * d2;
        } else {
            double d1 = (-g_even(psi_vec, i + 2) + 8.0 * g_even(psi_vec, i + 1)
                         - 8.0 * g_even(psi_vec, i - 1) + g_even(psi_vec, i - 2)) / (12.0 * dr);
            lap = d2 + 2.0 * d1 / (i * dr);
        }
        dpsidt[i] = psi_dot_vec[i];
        d2psidt2[i] = -3.0 * H * psi_dot_vec[i] + cs2_a2 * lap;
    }
    dpsidt[N - 1] = d2psidt2[N - 1] = 0.0;
}

static Diagnostics run_case(double mu, int N, double r_max_over_rm, double t_end_over_tm, double cfl) {
    const double w = 1.0 / 3.0;
    const double t0 = 0.5, a0 = 1.0, H0 = 1.0, rm = 10.0, tm = 50.0;
    const double t_end = t_end_over_tm * tm;
    const double r_max = r_max_over_rm * rm;
    const double dr = r_max / (N - 1);

    std::vector<double> r(N);
    State s{std::vector<double>(N), std::vector<double>(N), std::vector<double>(N), std::vector<double>(N)};
    std::vector<double> psi_lin(N), psi_dot(N);

    for (int i = 0; i < N; ++i) {
        r[i] = i * dr;
        double q = r[i] / rm;
        double z = mu * std::exp(-q * q);
        double zp = (-2.0 * q / rm) * z;
        double zpp = (4.0 * q * q - 2.0) / (rm * rm) * z;
        double e2z = std::exp(-2.0 * z);
        double lap_z = (i == 0) ? (-6.0 * mu / (rm * rm)) : (zpp + 2.0 * zp / r[i]);
        double d_com = -(4.0 / 9.0) * e2z / (a0 * a0 * H0 * H0) * (lap_z + 0.5 * zp * zp);
        double d_bar = (i == 0)
            ? (8.0 / 3.0) * mu * e2z / (a0 * a0 * H0 * H0 * rm * rm)
            : -(2.0 / 3.0) * e2z / (a0 * a0 * H0 * H0) * (2.0 * zp / r[i] + zp * zp);
        s.Z[i] = z;
        s.del[i] = d_com;
        s.dM[i] = d_bar;
        s.dU[i] = -0.25 * d_bar;

        double d_lin0 = -(4.0 / 9.0) * lap_z / (a0 * a0 * H0 * H0);
        psi_lin[i] = -z;
        psi_dot[i] = (H0 / 4.0) * d_lin0;
    }

    auto alloc_s = [&]() {
        return State{std::vector<double>(N), std::vector<double>(N), std::vector<double>(N), std::vector<double>(N)};
    };
    State k1 = alloc_s(), k2 = alloc_s(), k3 = alloc_s(), k4 = alloc_s(), tmp = alloc_s();
    std::vector<double> lp1(N), lv1(N), lp2(N), lv2(N), lp3(N), lv3(N), lp4(N), lv4(N), ptmp(N), vtmp(N);

    const double cs = 1.0 / std::sqrt(3.0);
    double t = t0;
    while (t < t_end) {
        double a_t = std::sqrt(2.0 * t);
        double dt = std::min(cfl * a_t * dr / cs, 0.03 * t);
        if (t + dt > t_end) dt = t_end - t;

        compute_rhs(t, s, r, N, dr, w, k1);
        for (int i = 0; i < N; ++i) {
            tmp.Z[i] = s.Z[i] + 0.5 * dt * k1.Z[i];
            tmp.dU[i] = s.dU[i] + 0.5 * dt * k1.dU[i];
            tmp.dM[i] = s.dM[i] + 0.5 * dt * k1.dM[i];
            tmp.del[i] = s.del[i] + 0.5 * dt * k1.del[i];
        }
        compute_rhs(t + 0.5 * dt, tmp, r, N, dr, w, k2);
        for (int i = 0; i < N; ++i) {
            tmp.Z[i] = s.Z[i] + 0.5 * dt * k2.Z[i];
            tmp.dU[i] = s.dU[i] + 0.5 * dt * k2.dU[i];
            tmp.dM[i] = s.dM[i] + 0.5 * dt * k2.dM[i];
            tmp.del[i] = s.del[i] + 0.5 * dt * k2.del[i];
        }
        compute_rhs(t + 0.5 * dt, tmp, r, N, dr, w, k3);
        for (int i = 0; i < N; ++i) {
            tmp.Z[i] = s.Z[i] + dt * k3.Z[i];
            tmp.dU[i] = s.dU[i] + dt * k3.dU[i];
            tmp.dM[i] = s.dM[i] + dt * k3.dM[i];
            tmp.del[i] = s.del[i] + dt * k3.del[i];
        }
        compute_rhs(t + dt, tmp, r, N, dr, w, k4);
        for (int i = 0; i < N; ++i) {
            s.Z[i] += (dt / 6.0) * (k1.Z[i] + 2.0 * k2.Z[i] + 2.0 * k3.Z[i] + k4.Z[i]);
            s.dU[i] += (dt / 6.0) * (k1.dU[i] + 2.0 * k2.dU[i] + 2.0 * k3.dU[i] + k4.dU[i]);
            s.dM[i] += (dt / 6.0) * (k1.dM[i] + 2.0 * k2.dM[i] + 2.0 * k3.dM[i] + k4.dM[i]);
            s.del[i] += (dt / 6.0) * (k1.del[i] + 2.0 * k2.del[i] + 2.0 * k3.del[i] + k4.del[i]);
        }

        compute_rhs_lin(t, psi_lin.data(), psi_dot.data(), N, dr, lp1.data(), lv1.data());
        for (int i = 0; i < N; ++i) { ptmp[i] = psi_lin[i] + 0.5 * dt * lp1[i]; vtmp[i] = psi_dot[i] + 0.5 * dt * lv1[i]; }
        compute_rhs_lin(t + 0.5 * dt, ptmp.data(), vtmp.data(), N, dr, lp2.data(), lv2.data());
        for (int i = 0; i < N; ++i) { ptmp[i] = psi_lin[i] + 0.5 * dt * lp2[i]; vtmp[i] = psi_dot[i] + 0.5 * dt * lv2[i]; }
        compute_rhs_lin(t + 0.5 * dt, ptmp.data(), vtmp.data(), N, dr, lp3.data(), lv3.data());
        for (int i = 0; i < N; ++i) { ptmp[i] = psi_lin[i] + dt * lp3[i]; vtmp[i] = psi_dot[i] + dt * lv3[i]; }
        compute_rhs_lin(t + dt, ptmp.data(), vtmp.data(), N, dr, lp4.data(), lv4.data());
        for (int i = 0; i < N; ++i) {
            psi_lin[i] += (dt / 6.0) * (lp1[i] + 2.0 * lp2[i] + 2.0 * lp3[i] + lp4[i]);
            psi_dot[i] += (dt / 6.0) * (lv1[i] + 2.0 * lv2[i] + 2.0 * lv3[i] + lv4[i]);
        }
        t += dt;
    }

    double H_b = 1.0 / (2.0 * t);
    double a_b = std::sqrt(2.0 * t);
    std::vector<double> d_lin(N), u_gr(N);
    double max_ham = 0.0;
    for (int i = 0; i < N; ++i) {
        d_lin[i] = 4.0 * psi_dot[i] / H_b;
        u_gr[i] = H_b * a_b * r[i] * std::exp(s.Z[i]) * s.dU[i];
    }
    // Check exact Hamiltonian constraint d_r(r^3 e^{3Z} (1+dM)) / (3 r^2 e^{3Z} (1+r Z')) == 1 + del!
    for (int i = 2; i < N - 2; ++i) {
        double dZdr = (-s.Z[i + 2] + 8.0 * s.Z[i + 1] - 8.0 * s.Z[i - 1] + s.Z[i - 2]) / (12.0 * dr);
        double dMdr = (-s.dM[i + 2] + 8.0 * s.dM[i + 1] - 8.0 * s.dM[i - 1] + s.dM[i - 2]) / (12.0 * dr);
        double lhs = (1.0 + s.dM[i]) + r[i] * dMdr / (3.0 * (1.0 + r[i] * dZdr));
        double res = std::abs(lhs - (1.0 + s.del[i]));
        if (res > max_ham) max_ham = res;
    }

    double A_gr = 0.0, A_lin = 0.0;
    for (int i = 0; i < N - 5; ++i) {
        if (std::abs(s.del[i]) > A_gr) A_gr = std::abs(s.del[i]);
        if (std::abs(d_lin[i]) > A_lin) A_lin = std::abs(d_lin[i]);
    }
    int i_edge = 0;
    for (int i = N - 10; i >= 1; --i) {
        if (std::abs(s.del[i]) >= 0.01 * A_gr) { i_edge = i; break; }
    }
    int i_in_shell = i_edge;
    while (i_in_shell > 1 && s.del[i_in_shell] * s.del[i_edge] > 0.0) --i_in_shell;
    double d_shell = r[i_edge] - r[i_in_shell];

    double num = 0.0, den = 0.0, un = 0.0, ud = 0.0;
    double r_s = std::sqrt(2.0 * t_end / 3.0);
    for (int i = 1; i <= i_edge; ++i) {
        double rr = r[i];
        double diff = s.del[i] - d_lin[i];
        num += rr * rr * diff * diff;
        den += rr * rr * d_lin[i] * d_lin[i];
        if (rr > r_s - 2.0 * rm && rr < r_s + 2.0 * rm) {
            double upred = s.del[i] / (4.0 / std::sqrt(3.0));
            un += rr * rr * (u_gr[i] - upred) * (u_gr[i] - upred);
            ud += rr * rr * u_gr[i] * u_gr[i];
        }
    }

    Diagnostics d;
    d.mu = mu;
    d.t_over_tm = t_end_over_tm;
    d.A_delta_GR = A_gr;
    d.A_delta_lin = A_lin;
    d.R_A = A_gr / std::max(A_lin, 1e-30);
    d.Delta_delta = std::sqrt(num / std::max(den, 1e-30));
    d.d_over_rH = d_shell;
    d.max_ham_resid = max_ham;
    d.u_over_delta_rel_err = std::sqrt(un / std::max(ud, 1e-30));
    return d;
}

int main(int argc, char** argv) {
    int N = 701;
    double t_end_over_tm = 200.0;
    double r_max_over_rm = 14.0;
    double cfl = 0.30;
    if (argc >= 2) N = std::atoi(argv[1]);
    if (argc >= 3) t_end_over_tm = std::atof(argv[2]);
    if (argc >= 4) r_max_over_rm = std::atof(argv[3]);

    const double mus[] = {0.001, 0.1, 0.2, 0.4, -0.4, 0.6};
    std::cout << std::setprecision(10);
    std::cout << "{\n  \"N\": " << N << ",\n  \"t_end_over_tm\": " << t_end_over_tm
              << ",\n  \"r_max_over_rm\": " << r_max_over_rm << ",\n  \"cases\": [\n";
    for (size_t k = 0; k < sizeof(mus) / sizeof(mus[0]); ++k) {
        Diagnostics d = run_case(mus[k], N, r_max_over_rm, t_end_over_tm, cfl);
        std::cout << "    {\"mu\": " << d.mu
                  << ", \"t_over_tm\": " << d.t_over_tm
                  << ", \"A_delta_GR\": " << d.A_delta_GR
                  << ", \"A_delta_lin\": " << d.A_delta_lin
                  << ", \"R_A\": " << d.R_A
                  << ", \"Delta_delta\": " << d.Delta_delta
                  << ", \"d_over_rH\": " << d.d_over_rH
                  << ", \"max_ham_resid\": " << d.max_ham_resid
                  << ", \"u_over_delta_rel_err\": " << d.u_over_delta_rel_err
                  << "}" << (k + 1 < sizeof(mus) / sizeof(mus[0]) ? "," : "") << "\n";
    }
    std::cout << "  ]\n}\n";
    return 0;
}
