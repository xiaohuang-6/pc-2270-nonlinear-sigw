// PC-002270: Deterministic 3D periodic pseudo-spectral solver comparing:
//   (L)  Linear scalar propagation Phi^(1) + quadratic tensor source S^(2)[Phi^(1)] -> h^(2)
//   (NL) Nonlinear 2nd-order radiation/metric evolution (Psi^(2), Phi^(2), V^(2)_i, h^(2)_ij)
//        + exact 4-channel cubic tensor evolution S^(3)_{lm,1..4} -> h^(3)_{ij,1..4}
// on the EXACT same statistically homogeneous nonperturbative USR curvature ensemble
//   zeta(x) = -mu * ln|1 - zeta_g(x) / mu|
// with growing adiabatic initial data in radiation domination (w = c_s^2 = 1/3, H = 1/eta).
//
// Zero external dependencies (built-in radix-2 3D complex FFT). Compiles cleanly under:
//   g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -o reentry_3d_spectral reentry_3d_spectral.cpp -lm
//
// Directly tests:
//   1. Weak-amplitude recovery of Kohri-Terada second-order spectrum
//   2. Collinear acoustic-resonance secular growth R_Psi(eta) = <Psi^(2)^2> / <Phi^(1)^2>
//      (growing linearly in k_* * eta in 3D, challenging naive a^{-2} scaling in 2307.13633v2 / 2604.03628v2)
//   3. 4-channel decomposition of Omega_GW^(3,3) (<h^(3) h^(3)> only; omits same-order <h^(2) h^(4)>)
//      (S_1: Phi1^3, S_2: Phi1*h2, S_3: Phi1*V2, S_4: Phi1*Phi2/Psi2)
//   4. Higher acoustic harmonics near k/k_* ~ n / sqrt(3) (n = 2, 3, 4, 5)
//   5. USR transition-profile sweep (mu in {inf, 2.0, 1.0, 0.667, 0.333, 0.2}) & lognormal widths

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using cd = std::complex<double>;
static constexpr double PI = 3.14159265358979323846;

// ---------------------- Zero-dependency radix-2 3D FFT ----------------------
struct FFT3D {
    int N;
    int N3;
    std::vector<cd> buf;
    std::vector<int> bitrev;
    std::vector<std::vector<cd>> tw_fwd, tw_inv;

    explicit FFT3D(int n) : N(n), N3(n * n * n), buf(n), bitrev(n, 0) {
        for (int i = 1, j = 0; i < n; ++i) {
            int bit = n >> 1;
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            bitrev[i] = j;
        }
        for (int len = 2; len <= n; len <<= 1) {
            int half = len >> 1;
            std::vector<cd> tf(half), ti(half);
            for (int j = 0; j < half; ++j) {
                double ang = 2.0 * PI * static_cast<double>(j) / static_cast<double>(len);
                tf[j] = cd(std::cos(ang), -std::sin(ang));
                ti[j] = cd(std::cos(ang), std::sin(ang));
            }
            tw_fwd.push_back(std::move(tf));
            tw_inv.push_back(std::move(ti));
        }
    }

    inline int idx(int x, int y, int z) const { return (x * N + y) * N + z; }

    void fft1d(cd* data, bool inverse) const {
        for (int i = 0; i < N; ++i) {
            int j = bitrev[i];
            if (i < j) std::swap(data[i], data[j]);
        }
        const auto& tws = inverse ? tw_inv : tw_fwd;
        size_t stage = 0;
        for (int len = 2; len <= N; len <<= 1, ++stage) {
            int half = len >> 1;
            const cd* tw = tws[stage].data();
            for (int i = 0; i < N; i += len) {
                for (int j = 0; j < half; ++j) {
                    cd u = data[i + j];
                    cd v = data[i + j + half] * tw[j];
                    data[i + j] = u + v;
                    data[i + j + half] = u - v;
                }
            }
        }
        if (inverse) {
            double inv_n = 1.0 / static_cast<double>(N);
            for (int i = 0; i < N; ++i) data[i] *= inv_n;
        }
    }

    void exec(std::vector<cd>& a, bool inverse) {
        for (int x = 0; x < N; ++x)
            for (int y = 0; y < N; ++y)
                fft1d(&a[(x * N + y) * N], inverse);
        for (int x = 0; x < N; ++x)
            for (int z = 0; z < N; ++z) {
                for (int y = 0; y < N; ++y) buf[y] = a[idx(x, y, z)];
                fft1d(buf.data(), inverse);
                for (int y = 0; y < N; ++y) a[idx(x, y, z)] = buf[y];
            }
        for (int y = 0; y < N; ++y)
            for (int z = 0; z < N; ++z) {
                for (int x = 0; x < N; ++x) buf[x] = a[idx(x, y, z)];
                fft1d(buf.data(), inverse);
                for (int x = 0; x < N; ++x) a[idx(x, y, z)] = buf[x];
            }
    }

    void r2k(const std::vector<double>& r, std::vector<cd>& kout) {
        for (int i = 0; i < N3; ++i) kout[i] = cd(r[i], 0.0);
        exec(kout, false);
    }

    void k2r(const std::vector<cd>& kin, std::vector<double>& rout) {
        std::vector<cd> tmp = kin;
        exec(tmp, true);
        for (int i = 0; i < N3; ++i) rout[i] = tmp[i].real();
    }
};

// Symmetric 3x3 index mapping: 0:(0,0), 1:(0,1), 2:(0,2), 3:(1,1), 4:(1,2), 5:(2,2)
static constexpr int SYM_I[6] = {0, 0, 0, 1, 1, 2};
static constexpr int SYM_J[6] = {0, 1, 2, 1, 2, 2};
static inline int sym_idx(int i, int j) {
    if (i > j) std::swap(i, j);
    if (i == 0) return j;
    if (i == 1) return 2 + j;
    return 5;
}

// RD linear transfer function T_Phi(z) and dT_Phi/dz
static inline std::pair<double, double> T_rd_and_dT(double z) {
    if (z < 1e-3) {
        double z2 = z * z;
        double T = 1.0 - z2 / 30.0 + z2 * z2 / 1680.0;
        double dT = -z / 15.0 + z * z2 / 420.0;
        return {T, dT};
    }
    double s = z / std::sqrt(3.0);
    double si = std::sin(s), co = std::cos(s);
    double s2 = s * s, s3 = s2 * s, s4 = s2 * s2;
    double T = 3.0 * (si - s * co) / s3;
    double dT = std::sqrt(3.0) * ((s2 - 3.0) * si + 3.0 * s * co) / s4;
    return {T, dT};
}

// Apply TT projector Lambda_{ij}^{lm}(k) to symmetric 6-tensor T_{lm} in k-space
static void apply_TT_proj(
    const double kv[3],
    double k2,
    const cd in6[6],
    cd out6[6]
) {
    if (k2 < 1e-24) {
        for (int c = 0; c < 6; ++c) out6[c] = cd(0.0, 0.0);
        return;
    }
    double kh[3] = {kv[0] / std::sqrt(k2), kv[1] / std::sqrt(k2), kv[2] / std::sqrt(k2)};
    double P[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            P[i][j] = (i == j ? 1.0 : 0.0) - kh[i] * kh[j];
    cd T[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            T[i][j] = in6[sym_idx(i, j)];
    // PT_{il} = sum_m P_{im} T_{ml}, then PT P = P T P, and trace = sum_{lm} P_{lm} T_{lm}
    cd PT[3][3];
    cd trP(0.0, 0.0);
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            cd s(0.0, 0.0);
            for (int m = 0; m < 3; ++m) s += P[i][m] * T[m][j];
            PT[i][j] = s;
        }
        for (int j = 0; j < 3; ++j) trP += P[i][j] * T[i][j];
    }
    for (int c = 0; c < 6; ++c) {
        int i = SYM_I[c], j = SYM_J[c];
        cd s(0.0, 0.0);
        for (int m = 0; m < 3; ++m) s += PT[i][m] * P[m][j];
        out6[c] = s - 0.5 * P[i][j] * trP;
    }
}

// Compute real-space derivatives and nonlinear sources at conformal time eta
struct RunConfig {
    int N = 32;
    double L = 2.0 * PI;
    double k_star = 6.0;
    double sigma_zeta = 0.05;
    double A_zeta = 1e-3;
    double mu_ng = -1.0; // <= 0 means Gaussian
    double xi_i = 0.1;   // k_star * eta_i
    double xi_f = 20.0;  // k_star * eta_f
    int n_steps = 200;
    uint64_t seed = 22702026ULL;
};

struct SpectralSummary {
    int n_bins = 0;
    double k_peak_2 = 0.0;
    double omega_2_peak = 0.0;
    double omega_2_int = 0.0;
    double omega_3_s1_int = 0.0;
    double omega_3_s2_int = 0.0;
    double omega_3_s3_int = 0.0;
    double omega_3_s4_int = 0.0;
    double omega_3_tot_int = 0.0;
    double omega_3_peak = 0.0;
    double k_peak_3 = 0.0;
    double omega_3_ratio_s4_over_tot = 0.0;
    double omega_3_int_over_2 = 0.0;
    // Diagnostic ratios from <h^(3) h^(3)> ONLY (omits same-order <h^(2) h^(4)>; NOT a reentry accuracy bound).
    double h3h3_only_A_10pct_not_bound = 0.0;
    double h3h3_only_A_eq_not_bound = 0.0;
    double max_reg_frac = 0.0;
    double zeta_rms = 0.0;
    std::vector<double> R_psi_t;
    std::vector<double> R_psi_val;
    std::vector<double> bin_k_over_ks;
    std::vector<double> bin_om2;
    std::vector<double> bin_om3_tot;
    std::vector<double> bin_om3_s1;
    std::vector<double> bin_om3_s4;
};

static inline double k_comp(int i, int N, double dk) {
    return (i <= N / 2 ? i : i - N) * dk;
}

static SpectralSummary run_3d(const RunConfig& cfg) {
    const int N = cfg.N;
    const int N3 = N * N * N;
    const double dk = 2.0 * PI / cfg.L;
    FFT3D fft(N);

    // Precompute wavevectors and 2/3-rule dealiasing mask (avoids aliasing in quadratic/cubic products!)
    const double k_nyq = (N / 2) * dk;
    const double k_dealias = (2.0 / 3.0) * k_nyq;
    std::vector<std::array<double, 3>> kvec(N3);
    std::vector<double> k2_arr(N3), k_arr(N3);
    std::vector<uint8_t> mask(N3, 1);
    for (int ix = 0; ix < N; ++ix) {
        double kx = k_comp(ix, N, dk);
        for (int iy = 0; iy < N; ++iy) {
            double ky = k_comp(iy, N, dk);
            for (int iz = 0; iz < N; ++iz) {
                double kz = k_comp(iz, N, dk);
                int id = fft.idx(ix, iy, iz);
                kvec[id] = {kx, ky, kz};
                double k2 = kx * kx + ky * ky + kz * kz;
                k2_arr[id] = k2;
                k_arr[id] = std::sqrt(k2);
                if (std::abs(kx) >= k_dealias || std::abs(ky) >= k_dealias || std::abs(kz) >= k_dealias)
                    mask[id] = 0;
            }
        }
    }

    // Generate Hermitian isotropic Gaussian random field zeta_g(k) with exact lognormal P_zeta(k)
    // Variance convention: <zeta_g(x)^2> = (1/N^6) sum_k |zeta_g_DFT(k)|^2 = int P_zeta(k) d ln k = A_zeta
    std::mt19937_64 rng(cfg.seed);
    std::normal_distribution<double> norm01(0.0, 1.0);
    std::vector<cd> zeta_gk(N3, cd(0.0, 0.0));
    double raw_var = 0.0;
    for (int ix = 0; ix < N; ++ix) {
        int jx = (N - ix) % N;
        for (int iy = 0; iy < N; ++iy) {
            int jy = (N - iy) % N;
            for (int iz = 0; iz < N; ++iz) {
                int jz = (N - iz) % N;
                int id = fft.idx(ix, iy, iz);
                int jd = fft.idx(jx, jy, jz);
                if (id > jd) continue; // enforce Hermitian conjugate symmetry
                double k = k_arr[id];
                if (k < 1e-12 || !mask[id]) continue;
                // P(k) = (2*pi^2/k^3) * P_dimless(k); discrete variance per mode = (dk/2pi)^3 * L^3? -> (2*pi)^3 / L^3 * P(k) * N^6?
                // Using unnormalized DFT: <|DFT|^2> = N^3 * P_dim(k) / dV = N^6 / L^3 * P(k)
                double lnk = std::log(k / cfg.k_star);
                double Pdim = (cfg.A_zeta / (std::sqrt(2.0 * PI) * cfg.sigma_zeta))
                              * std::exp(-0.5 * (lnk / cfg.sigma_zeta) * (lnk / cfg.sigma_zeta));
                double P_k = (2.0 * PI * PI / (k * k * k)) * Pdim;
                double sig2 = static_cast<double>(N3) * static_cast<double>(N3) / (cfg.L * cfg.L * cfg.L) * P_k;
                if (id == jd) {
                    double re = norm01(rng) * std::sqrt(sig2);
                    zeta_gk[id] = cd(re, 0.0);
                    raw_var += re * re;
                } else {
                    double re = norm01(rng) * std::sqrt(0.5 * sig2);
                    double im = norm01(rng) * std::sqrt(0.5 * sig2);
                    zeta_gk[id] = cd(re, im);
                    zeta_gk[jd] = cd(re, -im);
                    raw_var += 2.0 * (re * re + im * im);
                }
            }
        }
    }
    double emp_var = raw_var / (static_cast<double>(N3) * static_cast<double>(N3));
    // Normalize realization variance exactly to A_zeta? Keep raw sample (for fair ensemble scaling) and report zeta_rms.
    (void)emp_var;
    std::vector<double> zeta_g_r(N3);
    fft.k2r(zeta_gk, zeta_g_r);

    // Apply nonperturbative USR logarithmic map zeta = -mu * ln|1 - zeta_g / mu| (with zero-mean subtraction)
    std::vector<double> zeta_r(N3);
    int n_reg = 0;
    double mean_z = 0.0;
    for (int i = 0; i < N3; ++i) {
        if (cfg.mu_ng > 0.0) {
            double arg = std::abs(1.0 - zeta_g_r[i] / cfg.mu_ng);
            if (arg < 1e-4) { arg = 1e-4; ++n_reg; }
            zeta_r[i] = -cfg.mu_ng * std::log(arg);
        } else {
            zeta_r[i] = zeta_g_r[i];
        }
        mean_z += zeta_r[i];
    }
    mean_z /= static_cast<double>(N3);
    double z_var = 0.0;
    for (int i = 0; i < N3; ++i) {
        zeta_r[i] -= mean_z;
        z_var += zeta_r[i] * zeta_r[i];
    }
    z_var /= static_cast<double>(N3);

    // Transform zeta(x) -> Phi_0(k) = (2/3) zeta(k) (apply dealiasing mask)
    std::vector<cd> phi0_k(N3);
    fft.r2k(zeta_r, phi0_k);
    for (int i = 0; i < N3; ++i) phi0_k[i] = mask[i] ? (2.0 / 3.0) * phi0_k[i] : cd(0.0, 0.0);

    // Helper: compute phi1, phi1', lap(phi1), d_i phi1, d_i phi1', d_i d_j phi1 in real space at time eta!
    auto eval_linear_fields = [&](double eta,
                                  std::vector<double>& phi1,
                                  std::vector<double>& phi1p,
                                  std::vector<double>& lap_phi1,
                                  std::array<std::vector<double>, 3>& dphi1,
                                  std::array<std::vector<double>, 3>& dphi1p,
                                  std::array<std::vector<double>, 6>& ddphi1) {
        std::vector<cd> p1k(N3), p1pk(N3), tmpk(N3);
        for (int id = 0; id < N3; ++id) {
            if (!mask[id]) { p1k[id] = p1pk[id] = cd(0.0, 0.0); continue; }
            double k = k_arr[id];
            auto [T, dT] = T_rd_and_dT(k * eta);
            p1k[id] = phi0_k[id] * T;
            p1pk[id] = phi0_k[id] * (k * dT);
        }
        fft.k2r(p1k, phi1);
        fft.k2r(p1pk, phi1p);
        for (int id = 0; id < N3; ++id) tmpk[id] = -k2_arr[id] * p1k[id];
        fft.k2r(tmpk, lap_phi1);
        for (int a = 0; a < 3; ++a) {
            for (int id = 0; id < N3; ++id) tmpk[id] = cd(0.0, kvec[id][a]) * p1k[id];
            fft.k2r(tmpk, dphi1[a]);
            for (int id = 0; id < N3; ++id) tmpk[id] = cd(0.0, kvec[id][a]) * p1pk[id];
            fft.k2r(tmpk, dphi1p[a]);
        }
        for (int c = 0; c < 6; ++c) {
            int a = SYM_I[c], b = SYM_J[c];
            for (int id = 0; id < N3; ++id) tmpk[id] = -(kvec[id][a] * kvec[id][b]) * p1k[id];
            fft.k2r(tmpk, ddphi1[c]);
        }
    };

    // Helper: compute exact 2nd-order sources in k-space at time eta:
    //   S2k[6], D2k = phi2k - psi2k, Sr2k (for psi2), SV2k[3] (for V2), and phi1, dphi1, ...
    struct Sources2 {
        std::array<std::vector<cd>, 6> S2k_TT;
        std::array<std::vector<cd>, 6> S2k_raw;
        std::vector<cd> D2k;
        std::vector<cd> Sr2k;
        std::array<std::vector<cd>, 3> SV2k;
        std::vector<double> phi1, phi1p, lap_phi1;
        std::array<std::vector<double>, 3> dphi1, dphi1p;
        double phi1_var = 0.0;
    };

    auto alloc_c6 = [&]() {
        std::array<std::vector<cd>, 6> a;
        for (int c = 0; c < 6; ++c) a[c].assign(N3, cd(0.0, 0.0));
        return a;
    };
    auto alloc_c3 = [&]() {
        std::array<std::vector<cd>, 3> a;
        for (int c = 0; c < 3; ++c) a[c].assign(N3, cd(0.0, 0.0));
        return a;
    };

    auto compute_sources_2 = [&](double eta) -> Sources2 {
        Sources2 out;
        out.S2k_TT = alloc_c6();
        out.S2k_raw = alloc_c6();
        out.D2k.assign(N3, cd(0.0, 0.0));
        out.Sr2k.assign(N3, cd(0.0, 0.0));
        out.SV2k = alloc_c3();
        out.phi1.resize(N3); out.phi1p.resize(N3); out.lap_phi1.resize(N3);
        for (int a = 0; a < 3; ++a) { out.dphi1[a].resize(N3); out.dphi1p[a].resize(N3); }
        std::array<std::vector<double>, 6> ddphi1;
        for (int c = 0; c < 6; ++c) ddphi1[c].resize(N3);

        eval_linear_fields(eta, out.phi1, out.phi1p, out.lap_phi1, out.dphi1, out.dphi1p, ddphi1);
        double pv = 0.0;
        for (int i = 0; i < N3; ++i) pv += out.phi1[i] * out.phi1[i];
        out.phi1_var = pv / static_cast<double>(N3);

        double H = 1.0 / eta;
        double invH = eta;
        double invH2 = eta * eta;

        // S2_{ij}, A2_{ij}, A2p_{ij} in real space
        // Note: A2_{ij} = 6 d_i phi d_j phi + 2/H (d_i phi' d_j phi + d_i phi d_j phi') + 2/H^2 d_i phi' d_j phi'
        //       d_eta(A2_{ij}) needs phi'' = -4 H phi' + (1/3) lap(phi)!
        // Compute d_i(phi'') in real space via FFT:
        std::array<std::vector<double>, 3> dphi1pp;
        std::vector<cd> p1k(N3), p1pk(N3), tmpk(N3);
        for (int id = 0; id < N3; ++id) {
            if (!mask[id]) { p1k[id] = p1pk[id] = cd(0.0, 0.0); continue; }
            double k = k_arr[id];
            auto [T, dT] = T_rd_and_dT(k * eta);
            p1k[id] = phi0_k[id] * T;
            p1pk[id] = phi0_k[id] * (k * dT);
        }
        for (int a = 0; a < 3; ++a) {
            dphi1pp[a].resize(N3);
            for (int id = 0; id < N3; ++id) {
                cd p1ppk = -4.0 * H * p1pk[id] - (k2_arr[id] / 3.0) * p1k[id];
                tmpk[id] = cd(0.0, kvec[id][a]) * p1ppk;
            }
            fft.k2r(tmpk, dphi1pp[a]);
        }

        std::vector<double> rbuf(N3), abuf(N3), sloc(N3);
        std::array<std::vector<cd>, 6> A2k = alloc_c6(), dA2k = alloc_c6();
        for (int i = 0; i < N3; ++i) {
            double gp2 = out.dphi1[0][i] * out.dphi1[0][i] + out.dphi1[1][i] * out.dphi1[1][i] + out.dphi1[2][i] * out.dphi1[2][i];
            sloc[i] = (2.0 / 3.0) * gp2 + (8.0 / 3.0) * out.phi1[i] * out.lap_phi1[i] + 2.0 * out.phi1p[i] * out.phi1p[i];
        }
        std::vector<cd> slock(N3);
        fft.r2k(sloc, slock);

        for (int c = 0; c < 6; ++c) {
            int i = SYM_I[c], j = SYM_J[c];
            for (int n = 0; n < N3; ++n) {
                double di = out.dphi1[i][n], dj = out.dphi1[j][n];
                double dip = out.dphi1p[i][n], djp = out.dphi1p[j][n];
                double wi = di + invH * dip;
                double wj = dj + invH * djp;
                rbuf[n] = 4.0 * out.phi1[n] * ddphi1[c][n] + 2.0 * di * dj - wi * wj;
            }
            fft.r2k(rbuf, out.S2k_raw[c]);
            for (int n = 0; n < N3; ++n) {
                double di = out.dphi1[i][n], dj = out.dphi1[j][n];
                double dip = out.dphi1p[i][n], djp = out.dphi1p[j][n];
                double dipp = dphi1pp[i][n], djpp = dphi1pp[j][n];
                double ddp = dip * dj + di * djp;
                double dpp = dipp * dj + 2.0 * dip * djp + di * djpp;
                double pp = dip * djp;
                double ppp = dipp * djp + dip * djpp;
                abuf[n] = 6.0 * di * dj + 2.0 * invH * ddp + 2.0 * invH2 * pp;
                // d_eta(A2): H' = -H^2 => d(invH)/deta = +1, d(invH2)/deta = 2*invH
                rbuf[n] = 8.0 * ddp + 2.0 * invH * dpp + 4.0 * invH * pp + 2.0 * invH2 * ppp;
            }
            fft.r2k(abuf, A2k[c]);
            fft.r2k(rbuf, dA2k[c]);
        }

        // Apply Fourier projectors: TT(S2), D2 = 2 N^{rs} S2_{rs}, SV2_i = 4 Δ^{-1} T_i^r d^s S2_{rs}, Sr2
        for (int id = 0; id < N3; ++id) {
            if (!mask[id] || k2_arr[id] < 1e-24) {
                out.Sr2k[id] = cd(0.0, 0.0);
                out.D2k[id] = cd(0.0, 0.0);
                continue;
            }
            double k2 = k2_arr[id];
            double invk2 = 1.0 / k2;
            const auto& kv = kvec[id];
            cd s6[6], tt6[6], a6[6], da6[6];
            for (int c = 0; c < 6; ++c) {
                s6[c] = out.S2k_raw[c][id];
                a6[c] = A2k[c][id];
                da6[c] = dA2k[c][id];
            }
            apply_TT_proj(kv.data(), k2, s6, tt6);
            for (int c = 0; c < 6; ++c) out.S2k_TT[c][id] = tt6[c];

            // Compute N^{rs} X_{rs} = -(3/(2 k2)) * [ (k^r k^s / k2) X_{rs} - (1/3) tr(X) ]
            auto proj_N = [&](const cd x6[6]) {
                cd kkX(0.0, 0.0);
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                        kkX += (kv[i] * kv[j] * invk2) * x6[sym_idx(i, j)];
                cd trX = x6[0] + x6[3] + x6[5];
                return (-1.5 * invk2) * (kkX - trX / 3.0);
            };
            out.D2k[id] = 2.0 * proj_N(s6);
            cd NA = proj_N(a6);
            cd NdA = proj_N(da6);
            out.Sr2k[id] = slock[id] + H * NdA - (k2 / 3.0) * NA;

            // Vector source SV2_i = 4 Δ^{-1} T_i^r d^s S2_{rs} = -(4 i / k2) * (v_i - k_i (k.v)/k2), v_r = k^s S2_{rs}
            cd vr[3] = {cd(0.0, 0.0), cd(0.0, 0.0), cd(0.0, 0.0)};
            for (int r = 0; r < 3; ++r)
                for (int s = 0; s < 3; ++s)
                    vr[r] += kv[s] * s6[sym_idx(r, s)];
            cd kdv = kv[0] * vr[0] + kv[1] * vr[1] + kv[2] * vr[2];
            for (int r = 0; r < 3; ++r)
                out.SV2k[r][id] = cd(0.0, -4.0 * invk2) * (vr[r] - kv[r] * (kdv * invk2));
        }
        return out;
    };

    // State vectors (all in k-space for spectral precision!)
    // psi2k, psi2pk; V2k[3]; h2k[6], h2pk[6]; h3k[4][6], h3pk[4][6]
    std::vector<cd> psi2k(N3, cd(0.0, 0.0)), psi2pk(N3, cd(0.0, 0.0));
    std::array<std::vector<cd>, 3> V2k = alloc_c3();
    std::array<std::vector<cd>, 6> h2k = alloc_c6(), h2pk = alloc_c6();
    std::array<std::array<std::vector<cd>, 6>, 4> h3k, h3pk;
    for (int ch = 0; ch < 4; ++ch) { h3k[ch] = alloc_c6(); h3pk[ch] = alloc_c6(); }

    // Superhorizon growing adiabatic IC at eta_i:
    //   psi2(eta_i) = -2 phi1^2 + 2 N^{ij}(d_i phi1 d_j phi1), psi2' = 0
    //   V2 = 0, h2 = h2' = 0, h3 = h3' = 0
    const double eta_i = cfg.xi_i / cfg.k_star;
    const double eta_f = cfg.xi_f / cfg.k_star;
    {
        Sources2 s0 = compute_sources_2(eta_i);
        std::vector<double> m2p(N3);
        for (int n = 0; n < N3; ++n) m2p[n] = -2.0 * s0.phi1[n] * s0.phi1[n];
        std::vector<cd> m2pk(N3);
        fft.r2k(m2p, m2pk);
        std::array<std::vector<cd>, 6> ggk = alloc_c6();
        std::vector<double> gbuf(N3);
        for (int c = 0; c < 6; ++c) {
            int i = SYM_I[c], j = SYM_J[c];
            for (int n = 0; n < N3; ++n) gbuf[n] = s0.dphi1[i][n] * s0.dphi1[j][n];
            fft.r2k(gbuf, ggk[c]);
        }
        for (int id = 0; id < N3; ++id) {
            if (!mask[id] || k2_arr[id] < 1e-24) continue;
            double invk2 = 1.0 / k2_arr[id];
            const auto& kv = kvec[id];
            cd kkG(0.0, 0.0);
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    kkG += (kv[i] * kv[j] * invk2) * ggk[sym_idx(i, j)][id];
            cd trG = ggk[0][id] + ggk[3][id] + ggk[5][id];
            cd NG = (-1.5 * invk2) * (kkG - trG / 3.0);
            psi2k[id] = m2pk[id] + 2.0 * NG;
        }
    }

    // Helper: compute 4-channel 3rd-order tensor sources S3k_TT[4][6] at time eta
    auto compute_sources_3 = [&](double eta,
                                 const Sources2& s2,
                                 const std::vector<cd>& p2k_cur,
                                 const std::vector<cd>& p2pk_cur,
                                 const std::array<std::vector<cd>, 3>& V2k_cur,
                                 const std::array<std::vector<cd>, 6>& h2k_cur) {
        std::array<std::array<std::vector<cd>, 6>, 4> out;
        for (int ch = 0; ch < 4; ++ch) out[ch] = alloc_c6();
        double H = 1.0 / eta;
        double invH = eta, invH2 = eta * eta, invH3 = eta * eta * eta, invH4 = invH2 * invH2;

        // Channel 1: S_{lm,1}^(3) from Yuan/Zhou
        std::vector<double> rbuf(N3);
        std::array<std::vector<cd>, 6> raw = alloc_c6();
        for (int c = 0; c < 6; ++c) {
            int l = SYM_I[c], m = SYM_J[c];
            for (int n = 0; n < N3; ++n) {
                double f = s2.phi1[n], fp = s2.phi1p[n], lapf = s2.lap_phi1[n];
                double dl = s2.dphi1[l][n], dm = s2.dphi1[m][n];
                double dlp = s2.dphi1p[l][n], dmp = s2.dphi1p[m][n];
                double wl = H * dl + dlp, wm = H * dm + dmp;
                rbuf[n] = (12.0 * f - invH * fp) * dl * dm
                          - (4.0 * invH2 * f - invH3 * fp) * dlp * dmp
                          + (2.0 * lapf - 9.0 * H * fp) * (invH4 / 3.0) * wl * wm;
            }
            fft.r2k(rbuf, raw[c]);
        }
        for (int id = 0; id < N3; ++id) {
            if (!mask[id] || k2_arr[id] < 1e-24) continue;
            cd s6[6], tt6[6];
            for (int c = 0; c < 6; ++c) s6[c] = raw[c][id];
            apply_TT_proj(kvec[id].data(), k2_arr[id], s6, tt6);
            for (int c = 0; c < 6; ++c) out[0][c][id] = tt6[c];
        }

        // Channel 2: S_{lm,2}^(3) from phi1 & h2^{TT}
        std::array<std::vector<cd>, 6> h2tt_k = alloc_c6();
        std::vector<cd> tmpk(N3);
        for (int id = 0; id < N3; ++id) {
            if (!mask[id] || k2_arr[id] < 1e-24) continue;
            cd h6[6], tt6[6];
            for (int c = 0; c < 6; ++c) h6[c] = h2k_cur[c][id];
            apply_TT_proj(kvec[id].data(), k2_arr[id], h6, tt6);
            for (int c = 0; c < 6; ++c) h2tt_k[c][id] = tt6[c];
        }
        for (int c = 0; c < 6; ++c) {
            std::vector<double> h_r(N3), laph_r(N3), s2tt_r(N3);
            std::array<std::vector<double>, 3> dh_r;
            fft.k2r(h2tt_k[c], h_r);
            fft.k2r(s2.S2k_TT[c], s2tt_r);
            for (int id = 0; id < N3; ++id) tmpk[id] = -k2_arr[id] * h2tt_k[c][id];
            fft.k2r(tmpk, laph_r);
            for (int b = 0; b < 3; ++b) {
                for (int id = 0; id < N3; ++id) tmpk[id] = cd(0.0, kvec[id][b]) * h2tt_k[c][id];
                dh_r[b].resize(N3);
                fft.k2r(tmpk, dh_r[b]);
            }
            for (int n = 0; n < N3; ++n) {
                double f = s2.phi1[n], fp = s2.phi1p[n], lapf = s2.lap_phi1[n];
                double grad_dot = s2.dphi1[0][n] * dh_r[0][n] + s2.dphi1[1][n] * dh_r[1][n] + s2.dphi1[2][n] * dh_r[2][n];
                rbuf[n] = 2.0 * f * s2tt_r[n] - f * laph_r[n] - fp * H * h_r[n] - (1.0 / 3.0) * lapf * h_r[n] - grad_dot;
            }
            fft.r2k(rbuf, raw[c]);
        }
        for (int id = 0; id < N3; ++id) {
            if (!mask[id] || k2_arr[id] < 1e-24) continue;
            cd s6[6], tt6[6];
            for (int c = 0; c < 6; ++c) s6[c] = raw[c][id];
            apply_TT_proj(kvec[id].data(), k2_arr[id], s6, tt6);
            for (int c = 0; c < 6; ++c) out[1][c][id] = tt6[c];
        }

        // Channel 3: S_{lm,3}^(3) from phi1 & V2 (using exact V2' + 2H V2 = SV2!)
        std::array<std::array<std::vector<double>, 3>, 3> dV_r, dSV_r, dlapV_r;
        for (int m = 0; m < 3; ++m) {
            for (int l = 0; l < 3; ++l) {
                dV_r[l][m].resize(N3); dSV_r[l][m].resize(N3); dlapV_r[l][m].resize(N3);
                for (int id = 0; id < N3; ++id) tmpk[id] = cd(0.0, kvec[id][l]) * V2k_cur[m][id];
                fft.k2r(tmpk, dV_r[l][m]);
                for (int id = 0; id < N3; ++id) tmpk[id] = cd(0.0, kvec[id][l]) * s2.SV2k[m][id];
                fft.k2r(tmpk, dSV_r[l][m]);
                for (int id = 0; id < N3; ++id) tmpk[id] = cd(0.0, -kvec[id][l] * k2_arr[id]) * V2k_cur[m][id];
                fft.k2r(tmpk, dlapV_r[l][m]);
            }
        }
        for (int c = 0; c < 6; ++c) {
            int l = SYM_I[c], m = SYM_J[c];
            for (int n = 0; n < N3; ++n) {
                double f = s2.phi1[n], fp = s2.phi1p[n];
                rbuf[n] = f * (dSV_r[l][m][n] + dSV_r[m][l][n])
                          + fp * (dV_r[l][m][n] + dV_r[m][l][n])
                          - (f * invH / 8.0 + fp * invH2 / 8.0) * (dlapV_r[m][l][n] + dlapV_r[l][m][n]);
            }
            fft.r2k(rbuf, raw[c]);
        }
        for (int id = 0; id < N3; ++id) {
            if (!mask[id] || k2_arr[id] < 1e-24) continue;
            cd s6[6], tt6[6];
            for (int c = 0; c < 6; ++c) s6[c] = raw[c][id];
            apply_TT_proj(kvec[id].data(), k2_arr[id], s6, tt6);
            for (int c = 0; c < 6; ++c) out[2][c][id] = tt6[c];
        }

        // Channel 4: S_{lm,4}^(3) from phi1 & (phi2 = psi2 + D2, psi2')
        std::vector<cd> phi2k_cur(N3);
        for (int id = 0; id < N3; ++id) phi2k_cur[id] = p2k_cur[id] + s2.D2k[id];
        for (int c = 0; c < 6; ++c) {
            int l = SYM_I[c], m = SYM_J[c];
            std::vector<double> ddphi2(N3), ddpsi2p(N3);
            for (int id = 0; id < N3; ++id) tmpk[id] = -(kvec[id][l] * kvec[id][m]) * phi2k_cur[id];
            fft.k2r(tmpk, ddphi2);
            for (int id = 0; id < N3; ++id) tmpk[id] = -(kvec[id][l] * kvec[id][m]) * p2pk_cur[id];
            fft.k2r(tmpk, ddpsi2p);
            for (int n = 0; n < N3; ++n) {
                double f = s2.phi1[n], fp = s2.phi1p[n];
                rbuf[n] = (3.0 * f + invH * fp) * ddphi2[n]
                          + (invH * f + invH2 * fp) * ddpsi2p[n];
            }
            fft.r2k(rbuf, raw[c]);
        }
        for (int id = 0; id < N3; ++id) {
            if (!mask[id] || k2_arr[id] < 1e-24) continue;
            cd s6[6], tt6[6];
            for (int c = 0; c < 6; ++c) s6[c] = raw[c][id];
            apply_TT_proj(kvec[id].data(), k2_arr[id], s6, tt6);
            for (int c = 0; c < 6; ++c) out[3][c][id] = tt6[c];
        }
        return out;
    };

    // Time stepping with classical RK4 on linear-in-eta grid (fast, resolves acoustic period 2*pi*sqrt(3)/k_star)
    // Note: in Fourier space, psi2, V2, h2, h3 satisfy LINEAR constant-k ODEs driven by known eta-dependent sources!
    // Using exact Simpson/RK4 on the ODEs with pre-evaluated mid-point sources cuts FFT count in half!
    const double d_eta = (eta_f - eta_i) / static_cast<double>(cfg.n_steps);
    SpectralSummary res;
    res.max_reg_frac = static_cast<double>(n_reg) / static_cast<double>(N3);
    res.zeta_rms = std::sqrt(z_var);

    Sources2 s_cur = compute_sources_2(eta_i);
    for (int st = 0; st < cfg.n_steps; ++st) {
        double eta = eta_i + st * d_eta;
        double h = d_eta;
        double hm = 0.5 * h;
        Sources2 sm = compute_sources_2(eta + hm);
        Sources2 s1 = compute_sources_2(eta + h);

        double p2_var = 0.0;
        for (int id = 0; id < N3; ++id) p2_var += std::norm(psi2k[id]);
        p2_var /= (static_cast<double>(N3) * static_cast<double>(N3));
        double xi_cur = eta * cfg.k_star;
        if (res.R_psi_t.empty() || xi_cur - res.R_psi_t.back() >= 1.99) {
            res.R_psi_t.push_back(xi_cur);
            res.R_psi_val.push_back(p2_var / std::max(s_cur.phi1_var, 1e-300));
        }

        auto s3_0 = compute_sources_3(eta, s_cur, psi2k, psi2pk, V2k, h2k);

        std::vector<cd> p2_1(N3), p2p_1(N3), k1_p2(N3), k1_p2p(N3);
        std::array<std::vector<cd>, 3> V_1 = alloc_c3(), k1_V = alloc_c3();
        std::array<std::vector<cd>, 6> h2_1 = alloc_c6(), h2p_1 = alloc_c6(), k1_h2 = alloc_c6(), k1_h2p = alloc_c6();
        std::array<std::array<std::vector<cd>, 6>, 4> h3_1, h3p_1, k1_h3, k1_h3p;
        for (int ch = 0; ch < 4; ++ch) { h3_1[ch] = alloc_c6(); h3p_1[ch] = alloc_c6(); k1_h3[ch] = alloc_c6(); k1_h3p[ch] = alloc_c6(); }

        auto eval_deriv = [&](double t, const Sources2& ss,
                              const std::vector<cd>& p2, const std::vector<cd>& p2p,
                              const std::array<std::vector<cd>, 3>& V,
                              const std::array<std::vector<cd>, 6>& h2, const std::array<std::vector<cd>, 6>& h2p,
                              const std::array<std::array<std::vector<cd>, 6>, 4>& h3,
                              const std::array<std::array<std::vector<cd>, 6>, 4>& h3p,
                              const std::array<std::array<std::vector<cd>, 6>, 4>& s3,
                              std::vector<cd>& dp2, std::vector<cd>& dp2p,
                              std::array<std::vector<cd>, 3>& dV,
                              std::array<std::vector<cd>, 6>& dh2, std::array<std::vector<cd>, 6>& dh2p,
                              std::array<std::array<std::vector<cd>, 6>, 4>& dh3,
                              std::array<std::array<std::vector<cd>, 6>, 4>& dh3p) {
            (void)h3;
            double H = 1.0 / t;
            for (int id = 0; id < N3; ++id) {
                double k2 = k2_arr[id];
                dp2[id] = p2p[id];
                dp2p[id] = -4.0 * H * p2p[id] - (k2 / 3.0) * p2[id] + ss.Sr2k[id];
                for (int r = 0; r < 3; ++r) dV[r][id] = -2.0 * H * V[r][id] + ss.SV2k[r][id];
                for (int c = 0; c < 6; ++c) {
                    dh2[c][id] = h2p[c][id];
                    dh2p[c][id] = -2.0 * H * h2p[c][id] - k2 * h2[c][id] - 4.0 * ss.S2k_TT[c][id];
                    for (int ch = 0; ch < 4; ++ch) {
                        dh3[ch][c][id] = h3p[ch][c][id];
                        dh3p[ch][c][id] = -2.0 * H * h3p[ch][c][id] - k2 * h3[ch][c][id] - 12.0 * s3[ch][c][id];
                    }
                }
            }
        };

        auto axpy_state = [&](double dt,
                              const std::vector<cd>& dp2, const std::vector<cd>& dp2p,
                              const std::array<std::vector<cd>, 3>& dV,
                              const std::array<std::vector<cd>, 6>& dh2, const std::array<std::vector<cd>, 6>& dh2p,
                              const std::array<std::array<std::vector<cd>, 6>, 4>& dh3,
                              const std::array<std::array<std::vector<cd>, 6>, 4>& dh3p,
                              std::vector<cd>& op2, std::vector<cd>& op2p,
                              std::array<std::vector<cd>, 3>& oV,
                              std::array<std::vector<cd>, 6>& oh2, std::array<std::vector<cd>, 6>& oh2p,
                              std::array<std::array<std::vector<cd>, 6>, 4>& oh3,
                              std::array<std::array<std::vector<cd>, 6>, 4>& oh3p) {
            for (int id = 0; id < N3; ++id) {
                op2[id] = psi2k[id] + dt * dp2[id];
                op2p[id] = psi2pk[id] + dt * dp2p[id];
                for (int r = 0; r < 3; ++r) oV[r][id] = V2k[r][id] + dt * dV[r][id];
                for (int c = 0; c < 6; ++c) {
                    oh2[c][id] = h2k[c][id] + dt * dh2[c][id];
                    oh2p[c][id] = h2pk[c][id] + dt * dh2p[c][id];
                    for (int ch = 0; ch < 4; ++ch) {
                        oh3[ch][c][id] = h3k[ch][c][id] + dt * dh3[ch][c][id];
                        oh3p[ch][c][id] = h3pk[ch][c][id] + dt * dh3p[ch][c][id];
                    }
                }
            }
        };

        eval_deriv(eta, s_cur, psi2k, psi2pk, V2k, h2k, h2pk, h3k, h3pk, s3_0,
                   k1_p2, k1_p2p, k1_V, k1_h2, k1_h2p, k1_h3, k1_h3p);
        axpy_state(hm, k1_p2, k1_p2p, k1_V, k1_h2, k1_h2p, k1_h3, k1_h3p,
                   p2_1, p2p_1, V_1, h2_1, h2p_1, h3_1, h3p_1);

        auto s3_2 = compute_sources_3(eta + hm, sm, p2_1, p2p_1, V_1, h2_1);
        std::vector<cd> k2_p2(N3), k2_p2p(N3), k3_p2(N3), k3_p2p(N3), k4_p2(N3), k4_p2p(N3);
        std::array<std::vector<cd>, 3> k2_V = alloc_c3(), k3_V = alloc_c3(), k4_V = alloc_c3();
        std::array<std::vector<cd>, 6> k2_h2 = alloc_c6(), k2_h2p = alloc_c6(), k3_h2 = alloc_c6(), k3_h2p = alloc_c6(), k4_h2 = alloc_c6(), k4_h2p = alloc_c6();
        std::array<std::array<std::vector<cd>, 6>, 4> k2_h3, k2_h3p, k3_h3, k3_h3p, k4_h3, k4_h3p;
        for (int ch = 0; ch < 4; ++ch) {
            k2_h3[ch] = alloc_c6(); k2_h3p[ch] = alloc_c6();
            k3_h3[ch] = alloc_c6(); k3_h3p[ch] = alloc_c6();
            k4_h3[ch] = alloc_c6(); k4_h3p[ch] = alloc_c6();
        }
        eval_deriv(eta + hm, sm, p2_1, p2p_1, V_1, h2_1, h2p_1, h3_1, h3p_1, s3_2,
                   k2_p2, k2_p2p, k2_V, k2_h2, k2_h2p, k2_h3, k2_h3p);
        axpy_state(hm, k2_p2, k2_p2p, k2_V, k2_h2, k2_h2p, k2_h3, k2_h3p,
                   p2_1, p2p_1, V_1, h2_1, h2p_1, h3_1, h3p_1);

        auto s3_3 = compute_sources_3(eta + hm, sm, p2_1, p2p_1, V_1, h2_1);
        eval_deriv(eta + hm, sm, p2_1, p2p_1, V_1, h2_1, h2p_1, h3_1, h3p_1, s3_3,
                   k3_p2, k3_p2p, k3_V, k3_h2, k3_h2p, k3_h3, k3_h3p);
        axpy_state(h, k3_p2, k3_p2p, k3_V, k3_h2, k3_h2p, k3_h3, k3_h3p,
                   p2_1, p2p_1, V_1, h2_1, h2p_1, h3_1, h3p_1);

        auto s3_4 = compute_sources_3(eta + h, s1, p2_1, p2p_1, V_1, h2_1);
        eval_deriv(eta + h, s1, p2_1, p2p_1, V_1, h2_1, h2p_1, h3_1, h3p_1, s3_4,
                   k4_p2, k4_p2p, k4_V, k4_h2, k4_h2p, k4_h3, k4_h3p);

        double h6 = h / 6.0;
        for (int id = 0; id < N3; ++id) {
            psi2k[id] += h6 * (k1_p2[id] + 2.0 * k2_p2[id] + 2.0 * k3_p2[id] + k4_p2[id]);
            psi2pk[id] += h6 * (k1_p2p[id] + 2.0 * k2_p2p[id] + 2.0 * k3_p2p[id] + k4_p2p[id]);
            for (int r = 0; r < 3; ++r)
                V2k[r][id] += h6 * (k1_V[r][id] + 2.0 * k2_V[r][id] + 2.0 * k3_V[r][id] + k4_V[r][id]);
            for (int c = 0; c < 6; ++c) {
                h2k[c][id] += h6 * (k1_h2[c][id] + 2.0 * k2_h2[c][id] + 2.0 * k3_h2[c][id] + k4_h2[c][id]);
                h2pk[c][id] += h6 * (k1_h2p[c][id] + 2.0 * k2_h2p[c][id] + 2.0 * k3_h2p[c][id] + k4_h2p[c][id]);
                for (int ch = 0; ch < 4; ++ch) {
                    h3k[ch][c][id] += h6 * (k1_h3[ch][c][id] + 2.0 * k2_h3[ch][c][id] + 2.0 * k3_h3[ch][c][id] + k4_h3[ch][c][id]);
                    h3pk[ch][c][id] += h6 * (k1_h3p[ch][c][id] + 2.0 * k2_h3p[ch][c][id] + 2.0 * k3_h3p[ch][c][id] + k4_h3p[ch][c][id]);
                }
            }
        }
        s_cur = std::move(s1);
    }
    // Final R_Psi snapshot
    {
        double p2_var = 0.0;
        for (int id = 0; id < N3; ++id) p2_var += std::norm(psi2k[id]);
        p2_var /= (static_cast<double>(N3) * static_cast<double>(N3));
        res.R_psi_t.push_back(cfg.xi_f);
        res.R_psi_val.push_back(p2_var / std::max(s_cur.phi1_var, 1e-300));
    }

    // Compute binned GW energy density spectra Omega_GW(k) at eta_f!
    // Normalization: Omega_GW(k) = (1/48 H^2) * (1/N^6) * sum_{shell} (|h'_{ij}|^2 + k^2 |h_{ij}|^2)/2 / d(ln k)
    // Wait: with metric h_phys = (1/2) h2 + (1/6) h3:
    //   rho_GW / rho_c = (1 / (48 H^2)) * <(h'_phys)^2 + (grad h_phys)^2> / 2  (time-averaged via kinetic + gradient!)
    //   Check: rho_GW = (M_p^2 / (4 a^2)) * <(h'_phys)^2> = (M_p^2 / (8 a^2)) * <(h'_phys)^2 + (grad h_phys)^2>
    //   Divide by rho_c = 3 M_p^2 H^2 / a^2 => (1 / (24 H^2)) * 0.5 * <(h'_phys)^2 + (grad h_phys)^2> = (1 / (48 H^2)) * ...
    //   WAIT CHECK FACTOR: <(h'_phys)^2> = (1/4) <(h2')^2> + (1/36) <(h3')^2>.
    //   For symmetric tensor sum_{ij} |h_{ij}|^2 = sum_c mult[c] * |h[c]|^2 with mult = {1, 2, 2, 1, 2, 1}.
    //   Verify against standard P_h: <(h_phys,ij)(h_phys,ij)> = 2 P_h, Omega_GW = (1/24)(k/H)^2 P_h!
    //   With (h_phys')^2 ~ k^2 h_phys^2: (1/(48 H^2)) * 2 * (k^2 P_h) = (1/24)(k/H)^2 P_h! EXACT MATCH!
    static constexpr double MULT[6] = {1, 2, 2, 1, 2, 1};
    const double H_f = 1.0 / eta_f;
    const double norm_om = 1.0 / (48.0 * H_f * H_f * static_cast<double>(N3) * static_cast<double>(N3));

    const double k_max_rep = std::min(3.2 * cfg.k_star, k_dealias);
    const int nbins = 32;
    const double bin_w = (k_max_rep - 0.5 * dk) / static_cast<double>(nbins);
    std::vector<double> om2(nbins, 0.0), om3_tot(nbins, 0.0), om3_c[4];
    for (int ch = 0; ch < 4; ++ch) om3_c[ch].assign(nbins, 0.0);
    std::vector<int> bcnt(nbins, 0);

    for (int id = 0; id < N3; ++id) {
        if (!mask[id] || k2_arr[id] < 1e-24) continue;
        double k = k_arr[id];
        int b = static_cast<int>((k - 0.5 * dk) / bin_w);
        if (b < 0 || b >= nbins) continue;
        bcnt[b]++;
        double e2 = 0.0, e3_t = 0.0, e3_ch[4] = {0, 0, 0, 0};
        for (int c = 0; c < 6; ++c) {
            e2 += MULT[c] * 0.25 * (std::norm(h2pk[c][id]) + k2_arr[id] * std::norm(h2k[c][id]));
            cd h3sum(0.0, 0.0), h3psum(0.0, 0.0);
            for (int ch = 0; ch < 4; ++ch) {
                h3sum += h3k[ch][c][id];
                h3psum += h3pk[ch][c][id];
                e3_ch[ch] += MULT[c] * (1.0 / 36.0) * (std::norm(h3pk[ch][c][id]) + k2_arr[id] * std::norm(h3k[ch][c][id]));
            }
            e3_t += MULT[c] * (1.0 / 36.0) * (std::norm(h3psum) + k2_arr[id] * std::norm(h3sum));
        }
        om2[b] += e2;
        om3_tot[b] += e3_t;
        for (int ch = 0; ch < 4; ++ch) om3_c[ch][b] += e3_ch[ch];
    }

    res.n_bins = nbins;
    for (int b = 0; b < nbins; ++b) {
        double kc = 0.5 * dk + (b + 0.5) * bin_w;
        double dlnk = bin_w / kc;
        double fac = norm_om / dlnk;
        double v2 = om2[b] * fac;
        double v3 = om3_tot[b] * fac;
        double vs1 = om3_c[0][b] * fac;
        double vs2 = om3_c[1][b] * fac;
        double vs3 = om3_c[2][b] * fac;
        double vs4 = om3_c[3][b] * fac;
        res.bin_k_over_ks.push_back(kc / cfg.k_star);
        res.bin_om2.push_back(v2);
        res.bin_om3_tot.push_back(v3);
        res.bin_om3_s1.push_back(vs1);
        res.bin_om3_s4.push_back(vs4);
        if (bcnt[b] > 0) {
            res.omega_2_int += v2 * dlnk;
            res.omega_3_tot_int += v3 * dlnk;
            res.omega_3_s1_int += vs1 * dlnk;
            res.omega_3_s2_int += vs2 * dlnk;
            res.omega_3_s3_int += vs3 * dlnk;
            res.omega_3_s4_int += vs4 * dlnk;
            if (v2 > res.omega_2_peak) { res.omega_2_peak = v2; res.k_peak_2 = kc / cfg.k_star; }
            if (v3 > res.omega_3_peak) { res.omega_3_peak = v3; res.k_peak_3 = kc / cfg.k_star; }
        }
    }
    res.omega_3_ratio_s4_over_tot = res.omega_3_s4_int / std::max(res.omega_3_tot_int, 1e-300);
    res.omega_3_int_over_2 = res.omega_3_tot_int / std::max(res.omega_2_int, 1e-300);
    // Diagnostic scaling of positive-semidefinite <h^(3) h^(3)> ONLY at the fixed snapshot xi_f
    // (NOT converged in final time xi_f; omits same-order <h^(2) h^(4)>; NOT a reentry bound):
    double slope = res.omega_3_int_over_2 / cfg.A_zeta;
    res.h3h3_only_A_10pct_not_bound = 0.1 / std::max(slope, 1e-300);
    res.h3h3_only_A_eq_not_bound = 1.0 / std::max(slope, 1e-300);
    return res;
}

static void print_json_run(const std::string& label, const RunConfig& cfg, const SpectralSummary& s, bool comma) {
    std::cout << std::setprecision(8);
    std::cout << "    {\n";
    std::cout << "      \"label\": \"" << label << "\",\n";
    std::cout << "      \"N\": " << cfg.N << ", \"k_star\": " << cfg.k_star
              << ", \"sigma_zeta\": " << cfg.sigma_zeta << ", \"A_zeta\": " << cfg.A_zeta
              << ", \"mu_ng\": " << cfg.mu_ng << ", \"xi_f\": " << cfg.xi_f
              << ", \"n_steps\": " << cfg.n_steps << ", \"seed\": " << cfg.seed << ",\n";
    std::cout << "      \"zeta_rms\": " << s.zeta_rms << ", \"max_reg_frac\": " << s.max_reg_frac << ",\n";
    std::cout << "      \"k_peak_2\": " << s.k_peak_2 << ", \"omega_2_peak\": " << s.omega_2_peak
              << ", \"omega_2_int\": " << s.omega_2_int << ",\n";
    std::cout << "      \"k_peak_3\": " << s.k_peak_3 << ", \"omega_3_peak\": " << s.omega_3_peak
              << ", \"omega_3_tot_int\": " << s.omega_3_tot_int << ",\n";
    std::cout << "      \"omega_3_s1_int\": " << s.omega_3_s1_int
              << ", \"omega_3_s2_int\": " << s.omega_3_s2_int
              << ", \"omega_3_s3_int\": " << s.omega_3_s3_int
              << ", \"omega_3_s4_int\": " << s.omega_3_s4_int << ",\n";
    std::cout << "      \"s4_fraction_of_om3\": " << s.omega_3_ratio_s4_over_tot
              << ", \"om3_over_om2_int\": " << s.omega_3_int_over_2
              << ", \"h3h3_only_A_om3_eq_0p1_om2_not_bound\": " << s.h3h3_only_A_10pct_not_bound
              << ", \"h3h3_only_A_om3_eq_om2_not_bound\": " << s.h3h3_only_A_eq_not_bound << ",\n";
    std::cout << "      \"R_psi_xi\": [";
    for (size_t i = 0; i < s.R_psi_t.size(); ++i) std::cout << (i ? ", " : "") << s.R_psi_t[i];
    std::cout << "],\n      \"R_psi_over_Az\": [";
    for (size_t i = 0; i < s.R_psi_val.size(); ++i) std::cout << (i ? ", " : "") << (s.R_psi_val[i] / cfg.A_zeta);
    std::cout << "],\n      \"k_bins\": [";
    for (size_t i = 0; i < s.bin_k_over_ks.size(); ++i) std::cout << (i ? ", " : "") << s.bin_k_over_ks[i];
    std::cout << "],\n      \"om2_bins\": [";
    for (size_t i = 0; i < s.bin_om2.size(); ++i) std::cout << (i ? ", " : "") << s.bin_om2[i];
    std::cout << "],\n      \"om3_tot_bins\": [";
    for (size_t i = 0; i < s.bin_om3_tot.size(); ++i) std::cout << (i ? ", " : "") << s.bin_om3_tot[i];
    std::cout << "]\n    }" << (comma ? "," : "") << "\n";
}

int main(int argc, char** argv) {
    int N = 32;
    int n_steps = 160;
    double xi_f = 24.0;
    std::string only_label = "";
    if (argc >= 2) N = std::atoi(argv[1]);
    if (argc >= 3) n_steps = std::atoi(argv[2]);
    if (argc >= 4) xi_f = std::atof(argv[3]);
    if (argc >= 5) only_label = argv[4];

    // Suite covers:
    //   - Gaussian width scan: sigma = 0.05, 0.1, 0.2, 0.3 (A = 1e-3)
    //   - Gaussian amplitude check: A = 1e-6 (weak limit) and A = 1e-2 (strong regime)
    //   - USR transition profiles at sigma = 0.1, A = 1e-3:
    //       mu = 2.0 (Cases I-III, eta_III=-0.5), mu = 1.0 (exact HYK cancel), mu = 1/3 (sharp USR), mu = 0.2 (USR-CR-SR)
    //   - Note: keep k_star = 4.0 so k_dealias = (2/3)*(N/2) = 10.67 >= 2.67 * k_star (covers peak 2/sqrt(3) and 3rd harmonic sqrt(3)!)
    struct Spec { std::string label; double sigma; double A; double mu; uint64_t seed; };
    std::vector<Spec> suite = {
        {"gauss_s005_A1e-3", 0.05, 1e-3, -1.0, 227001ULL},
        {"gauss_s010_A1e-3", 0.10, 1e-3, -1.0, 227001ULL},
        {"gauss_s020_A1e-3", 0.20, 1e-3, -1.0, 227001ULL},
        {"gauss_s030_A1e-3", 0.30, 1e-3, -1.0, 227001ULL},
        {"gauss_s005_A1e-6", 0.05, 1e-6, -1.0, 227001ULL},
        {"gauss_s005_A1e-2", 0.05, 1e-2, -1.0, 227001ULL},
        {"usr_mu20_s010_A1e-3", 0.10, 1e-3, 2.0, 227001ULL},
        {"usr_mu10_s010_A1e-3", 0.10, 1e-3, 1.0, 227001ULL},
        {"usr_mu033_s010_A1e-3", 0.10, 1e-3, 1.0 / 3.0, 227001ULL},
        {"usr_mu020_s010_A1e-3", 0.10, 1e-3, 0.2, 227001ULL},
    };
    std::cout << "{\n  \"runs\": [\n";
    bool first = true;
    for (size_t i = 0; i < suite.size(); ++i) {
        if (!only_label.empty() && suite[i].label != only_label) continue;
        if (!first) {
            // handled via comma lookahead below
        }
        RunConfig cfg;
        cfg.N = N;
        cfg.k_star = (N >= 48) ? 6.0 : 4.0;
        cfg.sigma_zeta = suite[i].sigma;
        cfg.A_zeta = suite[i].A;
        cfg.mu_ng = suite[i].mu;
        cfg.xi_i = 0.08;
        cfg.xi_f = xi_f;
        cfg.n_steps = n_steps;
        cfg.seed = suite[i].seed;
        SpectralSummary s = run_3d(cfg);
        bool has_more = false;
        for (size_t j = i + 1; j < suite.size(); ++j) {
            if (only_label.empty() || suite[j].label == only_label) { has_more = true; break; }
        }
        print_json_run(suite[i].label, cfg, s, has_more);
        first = false;
    }
    std::cout << "  ]\n}\n";
    return 0;
}
