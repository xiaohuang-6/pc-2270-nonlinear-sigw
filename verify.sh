#!/usr/bin/env bash
set -euo pipefail

export LC_ALL=C
export PYTHONHASHSEED=0
export PYTHONDONTWRITEBYTECODE=1

REPO_ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$REPO_ROOT"

mkdir -p data

TMPBIN="$(mktemp -d)"
trap 'rm -rf "$TMPBIN"' EXIT

echo "[1/8] Compiling zero-dependency ISO C++17 solvers (-Wall -Wextra -Wpedantic -Werror)"
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror \
    -o "$TMPBIN/misner_sharp_1d" submission/misner_sharp_1d.cpp -lm
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror \
    -o "$TMPBIN/reentry_3d_spectral" submission/reentry_3d_spectral.cpp -lm

echo "[2/8] Running first-principles SymPy GR derivation audit"
python3 -B submission/derive_newtonian_2nd_order.py

echo "[3/8] Running outward-rounded Arb/ACB and exact Si/Ci kernel certifications"
python3 -B submission/arb_sigw_kernels.py

echo "[4/8] Running primary-source symbolic errata verification"
python3 -B submission/verify_primary_sources.py

echo "[5/8] Running 1D full-GR Misner-Sharp horizon-reentry suite (N=701, t=200 t_m)"
"$TMPBIN/misner_sharp_1d" 701 200 14 > data/misner_sharp_1d_results.json

echo "[6/8] Running 3D pseudo-spectral nonlinear reentry + 4-channel h^(3) suite (N=32, 48 steps, xi_f=20.0 snapshot) and gauss_s005 final-time scan (xi_f=10,20,40,80 + dt/2)"
"$TMPBIN/reentry_3d_spectral" 32 48 20.0 > data/reentry_3d_results.json
"$TMPBIN/reentry_3d_spectral" 32 24 10.0 gauss_s005_A1e-3 > "$TMPBIN/ts_10.json"
"$TMPBIN/reentry_3d_spectral" 32 96 40.0 gauss_s005_A1e-3 > "$TMPBIN/ts_40.json"
"$TMPBIN/reentry_3d_spectral" 32 192 80.0 gauss_s005_A1e-3 > "$TMPBIN/ts_80.json"
"$TMPBIN/reentry_3d_spectral" 32 96 20.0 gauss_s005_A1e-3 > "$TMPBIN/ts_20_dt2.json"
python3 -B - "$TMPBIN" <<'PYEOF'
import json, os, sys
td = sys.argv[1]
r3_20 = [r for r in json.load(open("data/reentry_3d_results.json"))["runs"] if r["label"] == "gauss_s005_A1e-3"][0]
items = [
    json.load(open(os.path.join(td, "ts_10.json")))["runs"][0],
    r3_20,
    json.load(open(os.path.join(td, "ts_40.json")))["runs"][0],
    json.load(open(os.path.join(td, "ts_80.json")))["runs"][0],
    json.load(open(os.path.join(td, "ts_20_dt2.json")))["runs"][0],
]
snaps = []
for r in items:
    dxi = (r["xi_f"] - 0.08) / r["n_steps"]
    snaps.append({
        "xi_f": r["xi_f"],
        "n_steps": r["n_steps"],
        "dxi": round(dxi, 5),
        "omega_2_int": r["omega_2_int"],
        "omega_3_tot_int": r["omega_3_tot_int"],
        "om3_over_om2_int": r["om3_over_om2_int"],
        "om3_over_om2_pct": round(100.0 * r["om3_over_om2_int"], 4),
        "s4_fraction_of_om3": round(r["s4_fraction_of_om3"], 4),
        "R_psi_over_Az_final": round(r["R_psi_over_Az"][-1], 2),
    })
out = {
    "label": "gauss_s005_A1e-3",
    "converged_in_xi_f": False,
    "status": "NOT_CONVERGED_AT_XI_20",
    "snapshots": snaps,
}
with open("data/reentry_3d_time_scan.json", "w") as f:
    json.dump(out, f, indent=2, sort_keys=True)
    f.write("\n")
PYEOF

echo "[7/8] Building Revision-2 diagnostic summary (withdrawn bounds & non-convergence noted explicitly)"
python3 -B submission/usr_accuracy_map.py

echo "[8/8] Building deterministic SHA-256 manifest and running 16/16 tamper suite"
python3 -B submission/build_manifest.py
python3 -B submission/tamper_suite.py

PYC_COUNT="$(python3 -B -c 'import os; print(sum(1 for r,d,fs in os.walk(".") if ".git" not in r.split(os.sep) for f in fs if f.endswith(".pyc") or f.endswith(".pyo")))')"
echo "PYC_COUNT=${PYC_COUNT}"
test "$PYC_COUNT" -eq 0

python3 -B - <<'EOF'
import json
gr = json.load(open("data/gr_derivation_audit.json"))
ac = json.load(open("data/arb_certificates.json"))
ps = json.load(open("data/primary_source_audit.json"))
ms = json.load(open("data/misner_sharp_1d_results.json"))
r3 = json.load(open("data/reentry_3d_results.json"))
ts = json.load(open("data/reentry_3d_time_scan.json"))
um = json.load(open("data/usr_accuracy_map.json"))
tp = json.load(open("data/tamper_results.json"))
ms_map = {round(c["mu"], 4): c for c in ms["cases"]}
r3_map = {r["label"]: r for r in r3["runs"]}
yuan_map = {round(r["k_tilde"], 4): r for r in ac["yuan_1906_exact_kernels"]["rows"]}
coll = ac["collinear_psi2_secular_resonance"]
g01 = r3_map["gauss_s010_A1e-3"]
ts_fixed = [s["om3_over_om2_pct"] for s in ts["snapshots"][:4]]
summary = {
    "status": "PASS",
    "problem": "PC-002270",
    "classification": "partial_result",
    "linear_reentry_bounds": um["linear_reentry_accuracy_bounds_status"],
    "i2i4_refutation_claim": um["i2i4_refutation_claim_status"],
    "r3_late_time_extrapolation": um["r3_late_time_extrapolation_status"],
    "gr_S2_12_resid": gr["gr_2nd_order"]["S2_12_diff_vs_standard"],
    "gr_eq2_03_resid": gr["gr_2nd_order"]["eq2_03_diff_vs_exact"],
    "gr_ap_cos_diff_m2": gr["gr_2nd_order"]["antiparallel_Sr2_O_eta_m2_cos_diff"],
    "it_all_zero_in_ball": all(c["IT_zero_in_ball"] for c in ac["kt_and_gauge_cancellation"]["cases"]),
    "kt_Q1_arb_ball": ac["kt_table1"]["Q_1_arb_ball"],
    "kt_table1_max_rel_rad": ac["kt_table1"]["max_rel_rad"],
    "kt_table1_pub_overlaps": f"{sum(1 for r in ac['kt_table1']['rows'] if r['pub_rounding_ball_overlaps'])}/{len(ac['kt_table1']['rows'])}",
    "kt_max_table1_rel_diff": ac["kt_table1"]["max_table1_rel_diff"],
    "yuan_I2_sq_rel_err_vs_KT": ac["yuan_1906_exact_kernels"]["max_I2_sq_rel_err_vs_KT"],
    "yuan_I24_over_I22_kt1p15": yuan_map[1.15]["I24_over_I22"],
    "yuan_I24_over_I22_kt1p30": yuan_map[1.3]["I24_over_I22"],
    "psi2_resonance_condition": "|u_bar +/- v_bar| = 1",
    "parallel_u05_v05_slope_ratio": coll["slope_ratio"],
    "antiparallel_u15_v05_slope_ratio": coll["antiparallel_u15_v05_slope_ratio"],
    "antiparallel_u2_v1_slope_ratio": coll["antiparallel_u2_v1_slope_ratio"],
    "ms_mu0001_RA_Delta": [round(ms_map[0.001]["R_A"], 6), round(ms_map[0.001]["Delta_delta"], 6)],
    "ms_mu04_RA_Delta": [round(ms_map[0.4]["R_A"], 6), round(ms_map[0.4]["Delta_delta"], 6)],
    "ms_mum04_RA_Delta": [round(ms_map[-0.4]["R_A"], 6), round(ms_map[-0.4]["Delta_delta"], 6)],
    "r3_g010_xi20_s4_frac": round(g01["s4_fraction_of_om3"], 6),
    "r3_g010_xi20_om3_over_om2_A1e3": round(g01["om3_over_om2_int"], 6),
    "r3_g005_xi_10_20_40_80_pct": ts_fixed,
    "primary_findings": ps["n_findings"],
    "tamper_rejected": tp["status"],
}
print(json.dumps(summary, sort_keys=True))
EOF
