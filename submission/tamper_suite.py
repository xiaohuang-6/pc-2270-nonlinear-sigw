#!/usr/bin/env python3
"""
PC-002270: 16/16 adversarial tamper test suite.
Mutates isolated temporary copies of certified JSON outputs and manifest-tracked
files to verify that validate_repo() rejects every physical, algebraic, numeric,
and integrity corruption.
"""
from __future__ import annotations

import copy
import hashlib
import json
import os
import shutil
import tempfile


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def validate_repo(root: str) -> tuple[bool, str]:
    # 1. Manifest integrity
    mp = os.path.join(root, "manifest.json")
    if not os.path.isfile(mp):
        return False, "missing manifest.json"
    manifest = json.load(open(mp))
    for rel, expected in manifest["files"].items():
        fp = os.path.join(root, rel)
        if not os.path.isfile(fp):
            return False, f"missing tracked file {rel}"
        if sha256_file(fp) != expected:
            return False, f"sha256 mismatch {rel}"

    # 2. GR derivation checks
    gr = json.load(open(os.path.join(root, "data/gr_derivation_audit.json")))
    if gr["gr_2nd_order"]["S2_12_diff_vs_standard"] != "0":
        return False, "S2_12 residual nonzero"
    if gr["gr_2nd_order"]["eq2_03_diff_vs_exact"] != "0":
        return False, "eq2_03 residual nonzero"
    if gr["third_order_and_errata"]["S3_1_1906_minus_2106"] != "0":
        return False, "S3_1 mismatch"
    if gr["third_order_and_errata"]["Yuan_1906_eq403_over_KT_prefactor"] != "2":
        return False, "Yuan 1906 prefactor ratio corrupted"
    if gr["gr_2nd_order"].get("antiparallel_Sr2_O_eta_m2_cos_diff") != "18":
        return False, "antiparallel collinear resonance O(eta^-2) coeff corrupted"

    # 3. Arb certificates checks
    ac = json.load(open(os.path.join(root, "data/arb_certificates.json")))
    if not all(c["IT_zero_in_ball"] for c in ac["kt_and_gauge_cancellation"]["cases"]):
        return False, "IT gauge cancellation ball failed"
    q1 = float(ac["kt_table1"]["Q_1_computed"])
    if abs(q1 - 0.8222435639195268) > 1e-6:
        return False, "Q(1.0) out of tolerance"
    if float(ac["kt_table1"].get("max_rel_rad", 1.0)) > 1e-6:
        return False, "KT Table I Arb ball radius too large"
    kt_rows = {round(float(r["n_s"]), 4): r for r in ac["kt_table1"]["rows"]}
    if not kt_rows[1.0].get("pub_rounding_ball_overlaps", False):
        return False, "KT Table I Q(1.0) rounding ball mismatch"
    yuan_map = {round(r["k_tilde"], 4): r for r in ac["yuan_1906_exact_kernels"]["rows"]}
    if float(yuan_map[1.15]["I2_I4_bar"]) <= 0.0:
        return False, "I2*I4 at dominant peak kt=1.15 must be positive"
    if float(yuan_map[1.3]["I2_I4_bar"]) >= 0.0:
        return False, "I2*I4 at kt=1.30 must be negative"
    iov_map = {round(r["mu"], 4): r for r in ac["iovino_2412_hyk_correlator"]["rows"]}
    if not str(iov_map[1.0]["exact_HYK_E_arb"]).startswith("[1.00000"):
        return False, "HYK exact cancellation at mu=1 failed"
    if "DIVERGES" not in iov_map[0.3333]["exact_HYK_E_arb"]:
        return False, "HYK divergence at mu=1/3 failed"
    sr = ac["collinear_psi2_secular_resonance"]["slope_ratio"]
    if abs(sr - 1.0) > 0.05:
        return False, "parallel collinear Psi^(2) slope ratio out of tolerance"
    sr_ap = ac["collinear_psi2_secular_resonance"].get("antiparallel_u15_v05_slope_ratio", 0.0)
    if abs(sr_ap - 1.0) > 0.05:
        return False, "antiparallel collinear Psi^(2) slope ratio out of tolerance"

    # 4. Misner-Sharp 1D full-GR checks
    ms = json.load(open(os.path.join(root, "data/misner_sharp_1d_results.json")))
    ms_map = {round(c["mu"], 4): c for c in ms["cases"]}
    if ms_map[0.001]["Delta_delta"] > 0.05:
        return False, "MS linear limit mu=0.001 failed"
    if ms_map[0.4]["R_A"] <= 1.0:
        return False, "MS nonlinear enhancement at mu=0.4 failed"
    if ms_map[-0.4]["R_A"] >= 1.0:
        return False, "MS nonlinear suppression at mu=-0.4 failed"

    # 5. 3D pseudo-spectral checks
    r3 = json.load(open(os.path.join(root, "data/reentry_3d_results.json")))
    r3_map = {r["label"]: r for r in r3["runs"]}
    g01 = r3_map["gauss_s010_A1e-3"]
    if g01["s4_fraction_of_om3"] <= 0.5:
        return False, "S4 channel must dominate om3"
    if g01["om3_over_om2_int"] <= 0.0:
        return False, "om3_over_om2_int must be positive"

    # 6. Primary-source audit checks
    ps = json.load(open(os.path.join(root, "data/primary_source_audit.json")))
    if ps["n_findings"] != 10 or not ps["all_verified"]:
        return False, "primary source findings count/status invalid"

    # 7. Revision-1 withdrawal integrity check
    um = json.load(open(os.path.join(root, "data/usr_accuracy_map.json")))
    pmap = {p["name"]: p for p in um["usr_transition_profile_map"]}
    if pmap["Sharp_USR_exact"]["HYK_L2_moment_finite"]:
        return False, "Sharp USR HYK L2 flag must be false"
    if um.get("linear_reentry_accuracy_bounds_status") != "WITHDRAWN":
        return False, "linear reentry accuracy bounds must remain WITHDRAWN"
    if um.get("i2i4_refutation_claim_status") != "WITHDRAWN":
        return False, "I2*I4 refutation claim must remain WITHDRAWN"
    if um.get("r3_late_time_extrapolation_status") != "WITHDRAWN":
        return False, "3D late-time extrapolation claim must remain WITHDRAWN"
    if um.get("r3_time_convergence_status") != "NOT_CONVERGED_AT_XI_20":
        return False, "3D final-time non-convergence status missing"

    return True, "OK"


def _mutate_json(root: str, rel: str, fn):
    p = os.path.join(root, rel)
    d = json.load(open(p))
    fn(d)
    with open(p, "w") as f:
        json.dump(d, f, indent=2, sort_keys=True)
        f.write("\n")
    # Update manifest ONLY for pure physics tests so the physics guard itself catches it!
    mp = os.path.join(root, "manifest.json")
    m = json.load(open(mp))
    m["files"][rel] = sha256_file(p)
    with open(mp, "w") as f:
        json.dump(m, f, indent=2, sort_keys=True)
        f.write("\n")


def main():
    base = os.getcwd()
    ok, msg = validate_repo(base)
    assert ok, f"Baseline validation failed: {msg}"

    tests = [
        ("T01_gr_S2_12_nonzero", lambda r: _mutate_json(r, "data/gr_derivation_audit.json", lambda d: d["gr_2nd_order"].__setitem__("S2_12_diff_vs_standard", "2*phi1"))),
        ("T02_gr_yuan_ratio_corrupt", lambda r: _mutate_json(r, "data/gr_derivation_audit.json", lambda d: d["third_order_and_errata"].__setitem__("Yuan_1906_eq403_over_KT_prefactor", "1"))),
        ("T03_arb_Q1_shifted", lambda r: _mutate_json(r, "data/arb_certificates.json", lambda d: d["kt_table1"].__setitem__("Q_1_computed", "0.9222"))),
        ("T04_arb_IT_ball_fail", lambda r: _mutate_json(r, "data/arb_certificates.json", lambda d: d["kt_and_gauge_cancellation"]["cases"][0].__setitem__("IT_zero_in_ball", False))),
        ("T05_arb_I24_sign_flip", lambda r: _mutate_json(r, "data/arb_certificates.json", lambda d: [x.__setitem__("I2_I4_bar", "+1.0e+02") for x in d["yuan_1906_exact_kernels"]["rows"] if round(x["k_tilde"], 4) == 1.3])),
        ("T06_arb_HYK_mu1_spurious", lambda r: _mutate_json(r, "data/arb_certificates.json", lambda d: [x.__setitem__("exact_HYK_E_arb", "[1.5242 +/- 1e-4]") for x in d["iovino_2412_hyk_correlator"]["rows"] if round(x["mu"], 4) == 1.0])),
        ("T07_arb_HYK_mu033_fake_finite", lambda r: _mutate_json(r, "data/arb_certificates.json", lambda d: [x.__setitem__("exact_HYK_E_arb", "[2.0 +/- 1e-4]") for x in d["iovino_2412_hyk_correlator"]["rows"] if round(x["mu"], 4) == 0.3333])),
        ("T08_arb_collinear_slope_corrupt", lambda r: _mutate_json(r, "data/arb_certificates.json", lambda d: d["collinear_psi2_secular_resonance"].__setitem__("slope_ratio", 0.5))),
        ("T09_ms_linear_limit_bad", lambda r: _mutate_json(r, "data/misner_sharp_1d_results.json", lambda d: [c.__setitem__("Delta_delta", 0.25) for c in d["cases"] if round(c["mu"], 4) == 0.001])),
        ("T10_ms_mu04_RA_inverted", lambda r: _mutate_json(r, "data/misner_sharp_1d_results.json", lambda d: [c.__setitem__("R_A", 0.85) for c in d["cases"] if round(c["mu"], 4) == 0.4])),
        ("T11_ms_mum04_RA_inverted", lambda r: _mutate_json(r, "data/misner_sharp_1d_results.json", lambda d: [c.__setitem__("R_A", 1.25) for c in d["cases"] if round(c["mu"], 4) == -0.4])),
        ("T12_3d_s4_not_dominant", lambda r: _mutate_json(r, "data/reentry_3d_results.json", lambda d: [x.__setitem__("s4_fraction_of_om3", 0.1) for x in d["runs"] if x["label"] == "gauss_s010_A1e-3"])),
        ("T13_3d_om3_negative", lambda r: _mutate_json(r, "data/reentry_3d_results.json", lambda d: [x.__setitem__("om3_over_om2_int", -0.1) for x in d["runs"] if x["label"] == "gauss_s010_A1e-3"])),
        ("T14_primary_finding_dropped", lambda r: _mutate_json(r, "data/primary_source_audit.json", lambda d: d.__setitem__("n_findings", 9))),
        ("T15_usr_bounds_unwithdrawn", lambda r: _mutate_json(r, "data/usr_accuracy_map.json", lambda d: d.__setitem__("linear_reentry_accuracy_bounds_status", "ACTIVE"))),
        ("T16_manifest_proof_byte_tamper", lambda r: open(os.path.join(r, "proof.md"), "ab").write(b" ")),
    ]

    results = []
    rejected = 0
    for name, mutator in tests:
        with tempfile.TemporaryDirectory() as td:
            dst = os.path.join(td, "repo")
            shutil.copytree(base, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "misner_sharp_1d", "reentry_3d_spectral"))
            mutator(dst)
            v_ok, v_msg = validate_repo(dst)
            is_rej = not v_ok
            if is_rej:
                rejected += 1
            results.append({"test": name, "rejected": is_rej, "reason": v_msg})

    out = {
        "total": len(tests),
        "rejected": rejected,
        "status": f"{rejected}/{len(tests)}",
        "all_rejected": rejected == len(tests),
        "tests": results,
    }
    with open(os.path.join(base, "data/tamper_results.json"), "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")
    assert rejected == len(tests), f"Some tamper tests passed: {results}"


if __name__ == "__main__":
    main()
