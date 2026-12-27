#!/usr/bin/env python3
"""
PC-002270 (Revision 1): Diagnostic synthesis across USR profiles, lognormal
widths, 1D Misner-Sharp horizon reentry, and monochromatic scalar-only kernels.

IMPORTANT WITHDRAWALS (Revision 1, addressing reviewer comment 8106489340):
  1. The previously reported 1% / 5% / 10% USR and width accuracy bounds for
     linear scalar propagation during horizon reentry are WITHDRAWN:
       - The sharp-USR (2.22e-3) and USR-CR-SR (8.00e-4) values were simply
         0.02 * mu^2 from Taylor-expanding the shared primordial log map
         zeta = -mu ln|1 - zeta_g/mu| (comparing zeta vs zeta_g), which both
         linear and nonlinear reentry share and which says nothing about
         horizon-reentry evolution.
       - The remaining 3D pseudo-spectral values kept only the positive
         Newtonian-gauge <h^(3) h^(3)> term, omitted the same-order <h^(2) h^(4)>
         cross-correlator, and yield a positive integrated shift at A_zeta = 1e-2
         (+12.9% to +20.9%), opposite in sign to the full-GR suppression in
         arXiv:2612.13345v1 (-46% / -24% peak; -15% to -18% integrated).
  2. All claims that the sign of overline(I_2 I_4) refutes arXiv:2209.12404v2
     or explains full-GR peak suppression in arXiv:2612.13345v1 are WITHDRAWN:
     in our own table overline(I_2 I_4)/overline(I_2^2) is POSITIVE at the
     dominant peak (+2.126885 at k_tilde = 1.15) and across all sampled
     k_tilde in [1.7, 2.9]; a scalar-only monochromatic subset cannot fix the
     sign of full <h^(2) h^(4)> or SNR; and arXiv:2209.12404v2 explicitly
     stated it did not compute <h^(2) h^(4)> and only predicted its effect.

Outputs data/usr_accuracy_map.json with strictly separated raw diagnostics.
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

    usr_profiles = [
        {"name": "Gaussian_limit", "eta_H_II": None, "eta_H_III": 0.0, "mu": None, "f_NL": 0.0, "HYK_L2_finite": True},
        {"name": "Case_I_Wands_dual_2604", "eta_H_II": 3.5, "eta_H_III": -0.5, "mu": 2.0, "f_NL": 5.0 / 12.0, "HYK_L2_finite": True},
        {"name": "Case_II_repulsive_2604", "eta_H_II": 3.0, "eta_H_III": -0.5, "mu": 2.0, "f_NL": 5.0 / 12.0, "HYK_L2_finite": True},
        {"name": "Case_III_attractive_2604", "eta_H_II": 4.5, "eta_H_III": -0.5, "mu": 2.0, "f_NL": 5.0 / 12.0, "HYK_L2_finite": True},
        {"name": "Intermediate_USR", "eta_H_II": 3.5, "eta_H_III": -1.5, "mu": 2.0 / 3.0, "f_NL": 5.0 / 4.0, "HYK_L2_finite": False},
        {"name": "Sharp_USR_exact", "eta_H_II": 3.0, "eta_H_III": -3.0, "mu": 1.0 / 3.0, "f_NL": 2.5, "HYK_L2_finite": False},
        {"name": "Large_NG_USR_CR_SR_2604", "eta_H_II": 8.0, "eta_H_III": -5.0, "mu": 0.2, "f_NL": 25.0 / 6.0, "HYK_L2_finite": False},
    ]

    r3_map = {r["label"]: r for r in r3_data["runs"]}

    profile_table = []
    for p in usr_profiles:
        mu = p["mu"]
        run_key = {
            None: "gauss_s010_A1e-3",
            2.0: "usr_mu20_s010_A1e-3",
            1.0 / 3.0: "usr_mu033_s010_A1e-3",
            0.2: "usr_mu020_s010_A1e-3",
        }.get(mu)
        r3_entry = r3_map.get(run_key)
        # Purely primordial zeta vs zeta_g expansion value (0.02 * mu^2):
        # shared by BOTH linear and nonlinear reentry; NOT a reentry accuracy bound!
        primordial_0p02_mu2 = 0.02 * mu**2 if mu is not None else None
        profile_table.append({
            "name": p["name"],
            "eta_H_III": p["eta_H_III"],
            "mu": round(mu, 6) if mu is not None else "inf",
            "f_NL": round(p["f_NL"], 6),
            "HYK_L2_moment_finite": p["HYK_L2_finite"],
            "linear_reentry_bounds_1pct_5pct_10pct": "WITHDRAWN",
            "primordial_logmap_0p02_mu2_NOT_reentry_bound": f"{primordial_0p02_mu2:.4e}" if primordial_0p02_mu2 is not None else "inf",
            "h3h3_only_om3_over_om2_at_1e-3_NOT_bound": f"{r3_entry['om3_over_om2_int']:.4e}" if r3_entry else "N/A",
            "s4_frac_om3": f"{r3_entry['s4_fraction_of_om3']:.4f}" if r3_entry else "N/A",
            "max_reg_frac_at_1e-3": f"{r3_entry['max_reg_frac']:.3e}" if r3_entry else "N/A",
        })

    # Width scan diagnostics: juxtapose positive <h3 h3>-only extrapolation against
    # negative full-GR NR suppression in arXiv:2612.13345v1 (NOT a reentry bound).
    width_rows = []
    nr_peak_supp_1e2 = {0.05: -0.46, 0.30: -0.24}
    for sig in [0.05, 0.10, 0.20, 0.30]:
        key = f"gauss_s{int(round(sig*100)):03d}_A1e-3"
        r = r3_map[key]
        nr_val = nr_peak_supp_1e2.get(sig)
        width_rows.append({
            "sigma_zeta": sig,
            "k_peak_2_over_ks": round(r["k_peak_2"], 4),
            "k_peak_3_over_ks": round(r["k_peak_3"], 4),
            "linear_reentry_bound_status": "WITHDRAWN",
            "h3h3_only_om3_over_om2_at_1e-3": f"{r['om3_over_om2_int']:.4e}",
            "h3h3_only_positive_extrap_A1e-2_NOT_bound": f"+{10.0 * r['om3_over_om2_int']:.4f}",
            "s4_frac_of_om3": f"{r['s4_fraction_of_om3']:.4f}",
            "published_NR_peak_change_A1e-2_2612": nr_val,
            "sign_vs_2612_NR": "OPPOSITE (positive <h3 h3>-only vs negative full-GR NR)" if nr_val is not None else "N/A (no published anchor at this width)",
            "R_psi_over_Az_final": round(r["R_psi_over_Az"][-1], 4),
            "R_psi_over_Az_initial": round(r["R_psi_over_Az"][0], 4),
            "R_psi_growth_ratio": round(r["R_psi_over_Az"][-1] / max(r["R_psi_over_Az"][0], 1e-30), 4),
        })

    # 1D exact-GR Misner-Sharp vs linear comoving PT summary (unaffected by <h2 h4> or log-map caveat)
    ms_cases = ms_data["cases"]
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

    # Scalar-only monochromatic Yuan-1906 subset diagnostics (showing mixed sign)
    yuan_rows = {round(r["k_tilde"], 4): r for r in arb_data["yuan_1906_exact_kernels"]["rows"]}

    # Collinear resonance Newtonian-gauge diagnostic only (NOT a gauge-invariant Omega_GW bound)
    r3_s010 = r3_map["gauss_s010_A1e-3"]
    xi_f = r3_s010["R_psi_xi"][-1]
    R_end_over_Az = r3_s010["R_psi_over_Az"][-1]
    c_3d_emp = R_end_over_Az / xi_f

    out = {
        "linear_reentry_accuracy_bounds_status": "WITHDRAWN",
        "i2i4_refutation_claim_status": "WITHDRAWN",
        "withdrawal_reasons": [
            "1a. Sharp-USR (2.22e-3) and USR-CR-SR (8.00e-4) values were simply 0.02*mu^2 from expanding the shared primordial log map zeta = -mu ln|1 - zeta_g/mu| (comparing zeta vs zeta_g), which says nothing about horizon-reentry evolution.",
            "1b. Remaining 3D pseudo-spectral values kept only the positive-semidefinite Newtonian-gauge <h^(3) h^(3)> term, omitted the same-order <h^(2) h^(4)> cross-correlator, and give a positive integrated shift at A_zeta = 1e-2 (+12.9% to +20.9%), opposite in sign to the full-GR suppression reported in arXiv:2612.13345v1 (-46%/-24% peak, -15% to -18% integrated).",
            "2. The scalar-only monochromatic overline(I_2 I_4) subset is positive at the dominant peak (+2.126885 at k_tilde = 1.15) and at all sampled k_tilde in [1.7, 2.9]; it cannot determine the sign of the full <h^(2) h^(4)> correlator or SNR, does not refute arXiv:2209.12404v2 (which explicitly stated it did not compute that term and only predicted its effect), and does not explain full-GR peak suppression in arXiv:2612.13345v1.",
        ],
        "usr_transition_profile_map": profile_table,
        "lognormal_width_map": width_rows,
        "misner_sharp_1d_summary": ms_summary,
        "yuan_1906_scalar_only_subset_key_modes": {
            "interpretation": "Scalar-only monochromatic subset only; does NOT determine sign of full <h^(2) h^(4)> or SNR, does NOT refute arXiv:2209.12404v2, and does NOT explain full-GR suppression in arXiv:2612.13345v1.",
            "near_peak_kt_1.15": yuan_rows[1.15],
            "neg_sample_kt_1.30": yuan_rows[1.3],
            "third_harmonic_kt_1.72": yuan_rows[1.72],
            "high_k_sample_kt_2.90": yuan_rows[2.9],
        },
        "collinear_resonance_newtonian_gauge_diagnostic": {
            "scope": "Newtonian-gauge perturbation-theory diagnostic only (Psi^(2) vs Phi^(1)); NOT a gauge-invariant Omega_GW or full-GR reentry bound.",
            "xi_f_3d": xi_f,
            "R_psi_over_Az_at_xi_f": round(R_end_over_Az, 4),
            "c_3d_empirical_Rpsi_over_Az_xi": round(c_3d_emp, 5),
            "A_zeta_for_Rpsi_10pct_at_xi_40pi_newtonian_only": f"{0.10 / (c_3d_emp * 40.0 * math.pi):.4e}",
            "A_zeta_for_Rpsi_1pct_at_xi_40pi_newtonian_only": f"{0.01 / (c_3d_emp * 40.0 * math.pi):.4e}",
        },
        "published_reference_anchors": {
            "Chang_2209_12404v2_A_star_mono_h3h3_only": 0.0176,
            "Chang_2209_12404v2_h2h4_note": "Explicitly uncomputed in arXiv:2209.12404v2; authors only predicted its effect.",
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
    print(f"Wrote {path} (linear_reentry_accuracy_bounds_status=WITHDRAWN, i2i4_refutation_claim_status=WITHDRAWN)")


if __name__ == "__main__":
    main()
