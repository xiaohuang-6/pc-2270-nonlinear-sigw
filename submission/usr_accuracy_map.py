#!/usr/bin/env python3
"""
PC-002270: Quantitative accuracy boundary map for linear scalar propagation
during horizon reentry across USR transition profiles and spectral widths.

Synthesizes:
  - data/arb_certificates.json (Yuan 1906 exact I_2/I_3/I_4, Iovino HYK exact E,
    collinear Psi^(2) secular resonance)
  - data/misner_sharp_1d_results.json (full-GR 1D Misner-Sharp peak dynamics)
  - data/reentry_3d_results.json (3D pseudo-spectral 2nd-order scalar + 3rd-order
    4-channel GW evolution across lognormal widths & USR log-map mu profiles)

Outputs data/usr_accuracy_map.json with explicit 1%, 5%, 10% and unity-crossover
amplitude thresholds A_zeta across:
  - USR transition family (Caravano et al. 2604.03628v2 Table I + sharp USR):
      Gaussian (mu = inf), Cases I-III (eta_III = -0.5, mu = 2.0),
      Intermediate (eta_III = -1.5, mu = 2/3), Sharp USR (eta_III = -3.0, mu = 1/3),
      USR-CR-SR (eta_III = -5.0, mu = 0.2)
  - Lognormal widths sigma_zeta in {0.05, 0.10, 0.20, 0.30} + monochromatic limit
  - Published full-GR NR anchor points from arXiv:2612.13345v1 (Ning et al. 2026)
"""
from __future__ import annotations

import json
import math
import os


def load_json(path: str) -> dict:
    with open(path) as f:
        return json.load(f)


def main():
    os.makedirs("data", exist_ok=True)
    arb_data = load_json("data/arb_certificates.json")
    ms_data = load_json("data/misner_sharp_1d_results.json")
    r3_data = load_json("data/reentry_3d_results.json")

    # 1. Exact USR transition profile family (mapping Caravano et al. 2604.03628v2 Table I)
    #    zeta = (1/eta_III) * ln|1 + eta_III * zeta_g| = -mu * ln|1 - zeta_g / mu|, mu = -1/eta_III, f_NL = 5/(6*mu)
    #    Superhorizon HYK non-Gaussianity validity boundary:
    #      - Exact L^2 pole threshold: mu > 3/4 (f_NL < 10/9)
    #      - Perturbative 1% / 5% / 10% accuracy of linear zeta = zeta_g:
    #        Var(zeta)/Var(zeta_g) = 1 + 2*(3/5*f_NL)^2 * A_zeta + ... = 1 + A_zeta / (2 mu^2) + O(A_zeta^2)
    #        (since zeta = zeta_g + zeta_g^2/(2 mu) + zeta_g^3/(3 mu^2) + ...,
    #         <zeta^2> = A_zeta + [1/(4 mu^2) + 2/(3 mu^2)] A_zeta^2 = A_zeta * [1 + (11/12) A_zeta / mu^2]!)
    #        Let's double check that exact Taylor coefficient:
    #          zeta = z + z^2/(2m) + z^3/(3m^2) + O(z^4)
    #          <zeta^2> = <z^2> + <(z^2/(2m))^2> + 2 <z * z^3/(3m^2)>
    #                   = sig^2 + (3/(4m^2) + 2*3/(3m^2)) sig^4 = sig^2 + (11/4) sig^4 / m^2!
    #        (Check: <z^4> = 3 sig^4 => (1/4)*3 + (2/3)*3 = 3/4 + 2 = 11/4!)
    #        So <zeta^2>/A_zeta - 1 = (11/4) * A_zeta / mu^2 (with <zeta> = sig^2/(2m) subtracted,
    #        subtracting mean removes (1/4) sig^4 / m^2 => Var(zeta)/A_zeta - 1 = (5/2) * A_zeta / mu^2!!)
    #        Verify: <(z^2 - sig^2)^2> = 2 sig^4 => (1/4)*2 + 2 = 5/2! EXACT!
    #        For Omega_GW^(2) ~ Var(zeta)^2 => fractional shift = 2 * (5/2) * A_zeta / mu^2 = 5 * A_zeta / mu^2!
    #        Wait: exact 10% threshold on the primordial non-Gaussian mapping ALONE (linear reentry):
    #          A_zeta^(NG, 10%) = 0.02 * mu^2!
    usr_profiles = [
        {"name": "Gaussian_limit", "eta_H_II": None, "eta_H_III": 0.0, "mu": None, "f_NL": 0.0, "HYK_L2_finite": True},
        {"name": "Case_I_Wands_dual_2604", "eta_H_II": 3.5, "eta_H_III": -0.5, "mu": 2.0, "f_NL": 5.0 / 12.0, "HYK_L2_finite": True},
        {"name": "Case_II_repulsive_2604", "eta_H_II": 3.0, "eta_H_III": -0.5, "mu": 2.0, "f_NL": 5.0 / 12.0, "HYK_L2_finite": True},
        {"name": "Case_III_attractive_2604", "eta_H_II": 4.5, "eta_H_III": -0.5, "mu": 2.0, "f_NL": 5.0 / 12.0, "HYK_L2_finite": True},
        {"name": "Intermediate_USR", "eta_H_II": 3.5, "eta_H_III": -1.5, "mu": 2.0 / 3.0, "f_NL": 5.0 / 4.0, "HYK_L2_finite": False},
        {"name": "Sharp_USR_exact", "eta_H_II": 3.0, "eta_H_III": -3.0, "mu": 1.0 / 3.0, "f_NL": 2.5, "HYK_L2_finite": False},
        {"name": "Large_NG_USR_CR_SR_2604", "eta_H_II": 8.0, "eta_H_III": -5.0, "mu": 0.2, "f_NL": 25.0 / 6.0, "HYK_L2_finite": False},
    ]

    # Map 3D runs by label
    r3_map = {r["label"]: r for r in r3_data["runs"]}
    gauss_ref = r3_map["gauss_s010_A1e-3"]
    dyn_A_10pct_s010 = gauss_ref["A_crit_int_10pct"]
    dyn_A_eq_s010 = gauss_ref["A_crit_int_eq"]

    profile_table = []
    for p in usr_profiles:
        mu = p["mu"]
        # Match 3D run if available
        run_key = {
            None: "gauss_s010_A1e-3",
            2.0: "usr_mu20_s010_A1e-3",
            1.0 / 3.0: "usr_mu033_s010_A1e-3",
            0.2: "usr_mu020_s010_A1e-3",
        }.get(mu)
        r3_entry = r3_map.get(run_key)
        dyn_cur = r3_entry["A_crit_int_10pct"] if r3_entry else dyn_A_10pct_s010
        if mu is None:
            ng_1pct = ng_5pct = ng_10pct = None
            A_eff_10 = dyn_cur
            A_eff_5 = 0.5 * dyn_cur
            A_eff_1 = 0.1 * dyn_cur
        else:
            # 1%, 5%, 10% threshold on Omega_GW ~ Var(zeta)^2 from log-map expansion 5*A/mu^2
            ng_1pct = 0.01 * mu**2 / 5.0
            ng_5pct = 0.05 * mu**2 / 5.0
            ng_10pct = 0.10 * mu**2 / 5.0
            # Combined conservative accuracy limit = min(dynamical nonlinear reentry, NG map)
            A_eff_1 = min(0.1 * dyn_cur, ng_1pct)
            A_eff_5 = min(0.5 * dyn_cur, ng_5pct)
            A_eff_10 = min(dyn_cur, ng_10pct)
        profile_table.append({
            "name": p["name"],
            "eta_H_III": p["eta_H_III"],
            "mu": round(mu, 6) if mu is not None else "inf",
            "f_NL": round(p["f_NL"], 6),
            "HYK_L2_moment_finite": p["HYK_L2_finite"],
            "A_zeta_NG_10pct_bound": f"{ng_10pct:.4e}" if ng_10pct is not None else "inf",
            "A_zeta_dyn_10pct_3d": f"{r3_entry['A_crit_int_10pct']:.4e}" if r3_entry else f"{dyn_A_10pct_s010:.4e}",
            "A_zeta_dyn_eq_3d": f"{r3_entry['A_crit_int_eq']:.4e}" if r3_entry else f"{dyn_A_eq_s010:.4e}",
            "A_zeta_linear_accurate_1pct": f"{A_eff_1:.4e}",
            "A_zeta_linear_accurate_5pct": f"{A_eff_5:.4e}",
            "A_zeta_linear_accurate_10pct": f"{A_eff_10:.4e}",
            "s4_frac_om3": f"{r3_entry['s4_fraction_of_om3']:.4f}" if r3_entry else "N/A",
            "max_reg_frac_at_1e-3": f"{r3_entry['max_reg_frac']:.3e}" if r3_entry else "0.0",
        })

    # 2. Width scan (Gaussian, comparing 3D spectral results vs full-GR NR benchmarks in arXiv:2612.13345v1)
    #    Published 2612.13345v1 anchors at A_zeta = 1e-2:
    #      sigma = 0.05: peak suppression ~46%, integrated power suppression ~15-18%
    #      sigma = 0.30: peak suppression ~24%, integrated power suppression ~15-18%
    width_rows = []
    nr_peak_supp_1e2 = {0.05: -0.46, 0.30: -0.24}
    for sig in [0.05, 0.10, 0.20, 0.30]:
        key = f"gauss_s{int(round(sig*100)):03d}_A1e-3"
        r = r3_map[key]
        width_rows.append({
            "sigma_zeta": sig,
            "k_peak_2_over_ks": round(r["k_peak_2"], 4),
            "k_peak_3_over_ks": round(r["k_peak_3"], 4),
            "om3_over_om2_at_1e-3": f"{r['om3_over_om2_int']:.4e}",
            "om3_over_om2_extrap_1e-2": f"{10.0 * r['om3_over_om2_int']:.4f}",
            "s4_frac_of_om3": f"{r['s4_fraction_of_om3']:.4f}",
            "A_crit_int_10pct": f"{r['A_crit_int_10pct']:.4e}",
            "A_crit_int_eq": f"{r['A_crit_int_eq']:.4e}",
            "published_NR_peak_change_A1e-2_2612": nr_peak_supp_1e2.get(sig),
            "R_psi_over_Az_final": round(r["R_psi_over_Az"][-1], 4),
            "R_psi_over_Az_initial": round(r["R_psi_over_Az"][0], 4),
            "R_psi_growth_ratio": round(r["R_psi_over_Az"][-1] / max(r["R_psi_over_Az"][0], 1e-30), 4),
        })

    # 3. Extract 1D Misner-Sharp linear accuracy threshold (Delta_delta <= 0.10 => mu_crit)
    ms_cases = ms_data["cases"]
    # Linear fit on Delta_delta / |mu| for small positive mu
    ms_summary = [
        {
            "mu": c["mu"],
            "R_A": round(c["R_A"], 4),
            "Delta_delta": round(c["Delta_delta"], 5),
            "d_over_rH": round(c["d_over_rH"], 2),
            "u_over_delta_rel_err": f"{c['u_over_delta_rel_err']:.3e}",
            "max_ham_resid": f"{c['max_ham_resid']:.3e}",
        }
        for c in ms_cases
    ]

    # 4. Monochromatic Yuan-1906 scalar-only <h^(2) h^(4)> vs <h^(3) h^(3)> crossover at key k_tildes
    yuan_rows = {round(r["k_tilde"], 4): r for r in arb_data["yuan_1906_exact_kernels"]["rows"]}
    kt_peak = yuan_rows[1.15]
    kt_neg = yuan_rows[1.3]
    kt_res3 = yuan_rows[1.72]

    # 5. Collinear resonance validity window: k_star * eta_NL = c / sqrt(A_zeta)
    #    For 2612.13345v1 simulation end time k_star * eta_f = 40*pi = 125.66:
    #      A_zeta * (k_star * eta_f)^2 <= 1 => A_zeta <= 1/(40*pi)^2 ~ 6.33e-5 (strict 1D)
    #    In 3D, R_Psi = c_3D * A_zeta * (k_star * eta_f) => linear scalar valid if c_3D * A_zeta * xi_f <= tol!
    r3_s010 = r3_map["gauss_s010_A1e-3"]
    xi_f = r3_s010["R_psi_xi"][-1]
    R_end_over_Az = r3_s010["R_psi_over_Az"][-1]
    c_3d_emp = R_end_over_Az / xi_f

    out = {
        "usr_transition_profile_map": profile_table,
        "lognormal_width_map": width_rows,
        "misner_sharp_1d_summary": ms_summary,
        "yuan_1906_key_modes": {
            "near_peak_kt_1.15": kt_peak,
            "neg_interference_kt_1.30": kt_neg,
            "third_harmonic_kt_1.72": kt_res3,
        },
        "collinear_resonance_horizon_window": {
            "xi_f_3d": xi_f,
            "R_psi_over_Az_at_xi_f": round(R_end_over_Az, 4),
            "c_3d_empirical_Rpsi_over_Az_xi": round(c_3d_emp, 5),
            "A_zeta_for_Rpsi_10pct_at_xi_40pi": f"{0.10 / (c_3d_emp * 40.0 * math.pi):.4e}",
            "A_zeta_for_Rpsi_1pct_at_xi_40pi": f"{0.01 / (c_3d_emp * 40.0 * math.pi):.4e}",
        },
        "published_reference_anchors": {
            "Chang_2209_12404v2_A_star_mono_h3h3_only": 0.0176,
            "Ning_2612_13345v1_NR_peak_supp_s005_A1e-2": "-46%",
            "Ning_2612_13345v1_NR_peak_supp_s030_A1e-2": "-24%",
            "Ning_2612_13345v1_NR_int_supp_A1e-2": "-15% to -18%",
            "Ning_2512_21151_MS_Table1_mu0001_RA_Delta": [1.001, 0.00161],
            "Ning_2512_21151_MS_Table1_mu04_RA_Delta": [1.769, 0.987],
            "Ning_2512_21151_MS_Table1_mum04_RA_Delta": [0.676, 0.446],
        },
    }
    path = os.path.join("data", "usr_accuracy_map.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()
