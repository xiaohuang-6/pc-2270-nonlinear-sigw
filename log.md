# PC-002270 Chronological Work and Verification Log

## Scope and Policy Basis

This log records the direct-physics partial result for **PC-002270** (*Nonlinear horizon-reentry corrections to scalar-induced gravitational-wave spectra*), using open-access arXiv LaTeX primary sources, first-principles SymPy GR derivations, outward-rounded `python-flint` Arb/ACB ball certifications, exact analytic $\mathrm{Si}/\mathrm{Ci}$ evaluations, and zero-dependency ISO C++17 numerical PDE solvers (1D exact-GR Misner–Sharp and 3D periodic pseudo-spectral 4-channel $h^{(3)}$).

## Phase 1: Primary-Source Collection and Scope Verification

1. Confirmed no prior submission by `xiaohuang-6` exists for `PC-2270` / `PC-002270` on `OpenRSI-Foundation/physics-commons` (`--state all` query across `PC-2270`, `PC-002270`, `scalar-induced`, `SIGW`, `induced gravitational`, `trispectrum`, and `ultra-slow-roll`).
2. Retrieved open-access arXiv LaTeX sources locally (not redistributed in git) for primary references and recent 2024–2026 literature:
   - `1804.08577v2` (Kohri & Terada, PRD 97, 123532)
   - `1906.11549v2` (Yuan, Chen, Huang, PRD 100, 081301; corrected misguessed ID `1912.02096` via `.bbl` lookup)
   - `1912.00785v3` (Inomata & Terada, PRD 101, 023523)
   - `2106.01641v3` (Zhou, Zhang, Zhu, Chang)
   - `2209.12404v2` (Chang, Kuang, Zhang, Zhou, CPC 47, 055104)
   - `2307.13633v2` (De Luca, Kehagias, Riotto, PRD 108, 063531)
   - `2412.06764v1` (Iovino, Matarrese, Perna, Ricciardone, Riotto, PLB 872, 140039)
   - `2512.21151` (Ning et al., nonlinear acoustic GWs and Misner–Sharp Table I)
   - `2603.05191v2` (Zhao, Wang, Zhu, Zhang)
   - `2604.03628v2` (Caravano, Franciolini, Renaux-Petel, PRD 2026)
   - `2612.13345v1` (Ning, Zeng, Cai, Wang, full-GR `GRChombo` SIGW)
3. Encountered arXiv API HTTP 429 during rapid batch search; resolved by extracting IDs from already-downloaded `.bbl` files and spacing `e-print` fetches by 2.0 s.

## Phase 2: Algebraic Derivations, Arb Certifications, and Caught Bugs

1. **`submission/derive_newtonian_2nd_order.py`:** First-pass SymPy script omitted `sub_psi1` (`psi1 -> phi1`) inside `to_1d`; fixed to invoke `eval_psi1(expr)` cleanly before substituting 1D test fields.
2. **`submission/arb_sigw_kernels.py` (multiple real bugs caught and fixed before certification):**
   - *Bug A (`ZeroDivisionError` at `mu=0.1, sigma=0.1` in preliminary probe):* Guarded `abs(1 - sig/mu) == 0 -> "inf"`.
   - *Bug B (dead `arb(0).add_error(...)` call):* `python-flint 0.9.0` does not expose `.add_error()`; replaced with `arb(mid, rad)`.
   - *Bug C (real published typo discovered while checking small-$x$ TT kernel):* `arXiv:1912.00785v3` Eq. (2.11) [`gw_TT.tex` line 179] omits the factor $x$ on $-3\sqrt{3}$ in $T_\sigma(x) = (-3\sqrt{3} + 9\sin(x/\sqrt{3}))/x^2$, yielding $f_{\rm TT}(1,1,0.01) = -1.764\times 10^9$ instead of $0.9999833$. Using the exact integral $T_\sigma(x) = (-3\sqrt{3}\,x + 9\sin(x/\sqrt{3}))/x^2$ restored exact agreement with Inomata & Terada Eq. (2.13) (`IT_zero_in_ball = True` for all 7 test triples). Added to `E5` in `submission/verify_primary_sources.py` (14/14 literal `.tex` substring hits confirmed locally).
   - *Bug D (flipped sign in small-$z$ Taylor branch of $T'_\psi(z)$):* Initial Taylor expansion wrote `+(s^4/12 - s^6/180)` instead of `-(s^4/12 - s^6/180)`, creating a $-1.30\times 10^{-10}$ residual at $(u,v,x)=(1,1,0.5)$. Fixing the sign drove `max_it_resid` to `9.751e-14` (`max_kt_err = 7.801e-13`).
   - *Bug E (`str(IN.mid())` parsing):* `python-flint` `.mid()` returns an `arb` ball, so parsing with `mp.mpf(str(IN.mid()))` raised `ValueError`; replaced with `IN.mid().str(60, radius=False)`.
   - *Bug F (missing `(s^2 - 1)^2` in large-$t$ asymptotic tail of `Q(n_s)`):* Caused an initial spurious $+24.5\%$ discrepancy at $n_s = 2.4$ (`881.61` vs `708.2`). Cross-checking with an independent analytic tail integral exposed the missing `(s^2 - 1)^2` factor (average value $8/15$); restoring it brought all 12 entries of Kohri & Terada Table I into agreement within `3.403e-04` (`Q(2.4) = 708.2281` vs `708.2`, `Q(1.0) = 0.8222435627` vs source comment `0.8222435684057772`). Also lowered `small_mask` threshold from `xi < 100` to `xi < 20` to prevent float64 overflow in `t^12`.
   - *Bug G (`acb.integral` branch cut at $t = 0$ in HYK correlator):* `acb` does not implement `.abs()`, and `t**(1/q)` introduced a branch-cut `NaN` at `mu = 2.0`. Replaced with direct entire-integrand integration for integer $p \ge 0$ (`mu = 1, 2`) and exact unit-fraction integer-power substitution $z = z_p \pm t^m$ ($m = 5$ for `mu = 0.8`, $p = -4/5$). Certified `mu = 2.0, 1.0, 0.8` in `0.01 s` with radii `3e-20`, `3e-21`, and `1.61e-17`.
   - *Bug H (collinear $\Psi^{(2)}$ slope factor $4\times$):* Initial analytic comment dropped `1/(u_b v_b) = 4` in $dT_1 dT_2$ at $\bar u = \bar v = 0.5$, comparing `emp = 15.05` against `9*sqrt(3)/4 = 3.897`. Deriving the exact universal collinear slope (where $N_{\rm fac} = 2\bar u\bar v$ cancels $1/(\bar u\bar v)$ identically) yields $9\sqrt{3} = 15.58845727$; extending integration to $y \in [200, 600]$ gave empirical slope `15.5994572` (ratio `1.000706`).
3. **Exact analytic `Si/Ci` Yuan (`1906.11549v2`) evaluator:** Verified `max |I_2^2 - 4 I_KT^2| / (4 I_KT^2) = 2.183e-77` (all negative powers of $\epsilon$ and $\ln\epsilon$ cancel to $<10^{-35}$ across 13, 30, and 50 terms for $f_2, f_3, f_4$). Found $\overline{I_2 I_4} > 0$ at 19/25 sampled points (including dominant peak $+2.126885$ at $\tilde{k}=1.15$ and all sampled $\tilde{k} \in [1.7, 2.9]$) and $\overline{I_2 I_4} < 0$ at 6/25 sampled points $\tilde{k} \in \{0.85, 1.18, 1.25, 1.3, 1.4, 1.5\}$ (e.g., $\overline{I_2 I_4}/\overline{I_2^2} = -12.904$ at $\tilde{k}=1.30$) while $\overline{I_3^2}$ peaks sharply near $\tilde{k} = \sqrt{3}$ (`2.098e4` at $\tilde{k} = 1.72$). *[Revision 1 note: earlier interpretive claims that this refutes `2209.12404v2` or explains full-GR peak suppression were withdrawn in Phase 5.]*

## Phase 3: C++17 Nonlinear Horizon-Reentry Solvers and Caught Bugs

1. **`submission/reentry_3d_spectral.cpp`:**
   - Removed unused `A2k` overwrite, added precomputed FFT twiddle tables and `Sources2` caching across RK4 stages.
   - *Critical bug caught in `N=16` smoke test:* `S_{lm,1}^{(3)}` wrote `(12.0 - invH * fp)` instead of `(12.0 * f - invH * fp)`, making the leading term quadratic rather than cubic. Fixed and confirmed clean `N=16` scaling.
2. **`submission/misner_sharp_1d.cpp`:**
   - *Compiler warnings under `-Werror`:* Removed unused `grad_p_term` and `rho_b`.
   - *Boundary & cancellation bugs:* Fixed outer velocity derivative `ds.U[N-1] = -H_b * H_b * R_b` and exact FLRW outer ghost cells; eliminated $(HR)^2 \approx 19600$ catastrophic cancellation in $\Gamma^2 = 1 + U^2 - 2M/R$ by rewriting the exact nonperturbative Misner–Sharp system in FLRW-factored variables $(Z, \delta_U, \delta_M, \delta)$.
   - *Origin collocated $1/r$ instability caught via `mu=0.001` time/spatial trace:* Evolution matched linear theory to 4 digits through $t \approx 1216$ (`hmax = 1.2e-8`), then developed a localized 4-grid-point oscillation near `i = 0..4` where Kreiss–Oliger dissipation had been skipped (`if (i >= 2 && i < N - 2)`), driving `dU0` to `NaN` by $t \approx 9300$. Enabling even-reflected 4th-order KO dissipation across `i < N - 2` with `ko = 0.50` ($O(\Delta r^3)$ convergent) completely stabilized all 6 $\mu$ cases and matched `arXiv:2512.21151` Table I at $N=401$ (`mu=0.001`: $R_A = 1.00083$ vs $1.001$; `mu=0.4`: $R_A = 1.7760$ vs $1.769$, $\Delta_\delta = 0.9895$ vs $0.987$; `mu=-0.4`: $R_A = 0.6720$ vs $0.676$, $\Delta_\delta = 0.4478$ vs $0.446$).

## Phase 4: Production Run, Verification Gates, and Packaging

1. **First production compute run (single-core CPU compute node):**
   - `submission/derive_newtonian_2nd_order.py` (`2m02.8s`): All 0th/1st/2nd-order Einstein residuals = `0`, collinear 1D $S_r^{(2)}$ exact $O(\eta^{-2})$ coefficients = `+18` / `-18` (`O(eta^-1) = 0`), `S3_1` diff = `0`, and errata residuals confirmed (`E1`, `E6`, `E7`).
   - Caught `mp.mp.dps` leak in `arb_sigw_kernels.py`: `certify_kt_table1()` lowered `mp.mp.dps` from `80` to `30` without restoring it, triggering the `max_pole < 1e-35` assertion in `certify_yuan_1906()`. Fixed by saving/restoring `mp.mp.dps` in `certify_kt_table1()` and setting `mp.mp.dps = 80` in `certify_yuan_1906()`.
   - Re-ran remaining pipeline (`arb_sigw_kernels.py` `5.5s`, `verify_primary_sources.py` `0.9s`, `misner_sharp_1d` `N=401/701/1001` in `0.46s/1.29s/2.56s`, `reentry_3d_spectral` `N=32, 48 steps, xi_f=20.0` in `6m13.8s`, `usr_accuracy_map.py` `0.49s`).
2. **Polish before double-run `verify.sh`:** Fixed minor `y=200` -> `y=600` print string in `arb_sigw_kernels.py`, updated `usr_accuracy_map.py` to use `r3_entry['A_crit_int_10pct']` for `Case_I..III` (`6.5247e-3 < 6.6137e-3`), and excluded `tamper_results.json` from `build_manifest.py` to guarantee zero circularity and byte-identical double-run replay.
3. **Final verification status (initial submission):** Double-run `verify.sh` on single-core CPU compute node exited 0 and produced byte-identical outputs (`sha256sum`: `b6f92f0785e221712f9dfcea1b4d0ed2059c9eafaf3925e6b37a5cd3aa353004`, `TAMPER_TESTS_REJECTED=16/16`, `PYC_COUNT=0`, `manifest.json` tracking 20 files), saved to `check_output.txt`.

## Phase 5: Revision 1 (Addressing Reviewer Comment `8106489340`)

1. **Withdrawal 1 — USR and width accuracy bounds for linear scalar propagation (`1% / 5% / 10%` columns):**
   - Explicitly withdrew all `1% / 5% / 10%` linear-scalar-propagation reentry accuracy bounds in `proof.md`, `README.md`, `submission/usr_accuracy_map.py`, `data/usr_accuracy_map.json`, `submission/reentry_3d_spectral.cpp` output labels (`A_crit_int_*` renamed to `h3h3_only_A_om3_eq_*_not_bound`), `verify.sh` summary JSON, and live issue `#9159`.
   - Documented clearly why: (a) sharp-USR (`2.22e-3`) and USR–CR–SR (`8.00e-4`) values were simply `0.02 * mu^2` from Taylor-expanding the shared primordial log map $\zeta = -\mu \ln|1 - \zeta_g/\mu|$ (saying nothing about horizon-reentry evolution), and (b) the remaining 3D values kept only positive-semidefinite Newtonian-gauge $\langle h^{(3)} h^{(3)} \rangle$, omitted same-order $\langle h^{(2)} h^{(4)} \rangle$, and give a positive extrapolated shift at $A_\zeta = 10^{-2}$ (`+12.9%` to `+20.9%`), opposite in sign to the full-GR suppression reported in `arXiv:2612.13345v1` (`-46%`/`-24%` peak, `-15%` to `-18%` integrated).
2. **Withdrawal 2 — `I_2 I_4` sign refutation / full-GR suppression claims:**
   - Explicitly withdrew all claims in `proof.md`, `README.md`, `submission/arb_sigw_kernels.py` (`physics_note`; removed `Acrit_I24_only_10pct`), `submission/verify_primary_sources.py` (`E8`), `submission/usr_accuracy_map.py`, and live issue `#9159` that $\overline{I_2 I_4}$ refutes `arXiv:2209.12404v2` or explains full-GR peak suppression in `arXiv:2612.13345v1`.
   - Recorded explicitly that 19/25 sampled points are positive — including the dominant peak (`+2.126885` at $\tilde{k}=1.15$) and all sampled $\tilde{k} \in [1.7, 2.9]$ — that a scalar-only monochromatic subset cannot determine the sign of full $\langle h^{(2)} h^{(4)} \rangle$ or SNR, and that `arXiv:2209.12404v2` explicitly noted it did not compute $\langle h^{(2)} h^{(4)} \rangle$ and only predicted its effect.
3. **Tamper guard update (`submission/tamper_suite.py`):** Strengthened `validate_repo()` to enforce `I2_I4_bar > 0` at $\tilde{k}=1.15$ (alongside `< 0` at $\tilde{k}=1.30$) and replaced `T15` with `T15_usr_bounds_unwithdrawn` asserting both withdrawal flags remain `"WITHDRAWN"`.
4. **Re-verification:** Rebuilt `manifest.json` and executed double-run `verify.sh` + clean-clone replay on a single-core CPU compute node (`c75046c572b3ed86516fd18bbcc50adb6ae4e0bb`, `sha256sum`: `99a32e796fc1103715f8c95c2cf26fa6599e3541bb3e7f8d4b5dbcf0a6ca4404`, `TAMPER_TESTS_REJECTED=16/16`, `PYC_COUNT=0`, `LEAK_HITS=0`).

## Phase 6: Revision 2 (Addressing Reviewer Comment `8110963480`)

1. **Rigorous 2D Arb/ACB certification of Kohri–Terada Table I $Q(n_s)$:**
   - Replaced the float64 NumPy quadrature in `certify_kt_table1()` with rigorous 2D `python-flint` Arb/ACB tensor-product `GL(24)` (`ctx.dps = 60`), IVT-certified nodes/weights, proved Cauchy–Chebyshev Bernstein-ellipse remainder bounds with non-wrapping complex-box bounds, Duffy triangles + positive convergent $\delta$-series at $(t,s)=(0,1)$, exponential maps $t = t_0 \mp e^{-y}$ ($y \le 44$) + analytic slit bound at $t_0 = \sqrt{3}-1$, and a closed-form analytic tail bound on $[e^\Xi, \infty)$.
   - Certified all 12 entries to `max_rel_rad = 3.168e-09` (`11/12` published rounding balls overlap; proved `Q(0.8) = [0.79585932 +/- 4.07e-9]` excludes Table I's `0.7956` by `+2.59e-4`, and `Q(1.0) = [0.822243564 +/- 7.87e-10]` matches independent 128-pt GL to `3.2e-14` while excluding the KT source comment `0.8222435684057772` by `4.49e-9`).
2. **3D $\Omega_3/\Omega_2$ final-time non-convergence:**
   - Added optional 5th CLI filter `only_label` to `submission/reentry_3d_spectral.cpp` and added deterministic generation of `data/reentry_3d_time_scan.json` inside `verify.sh`.
   - Measured `gauss_s005_A1e-3` at fixed $\Delta\xi \approx 0.415$: `0.7470%` ($\xi_f=10$), `1.2904%` ($\xi_f=20$), `1.5717%` ($\xi_f=40$), `1.9701%` ($\xi_f=80$), plus `1.3172%` at $\xi_f=20, \Delta\xi/2=0.2075$ (`2.1%` step-size shift).
   - Withdrew presenting 3D $\Omega_3/\Omega_2$ (and the `+12.9%` to `+20.9%` extrapolation) as late-time spectral changes; labeled all 10-run suite numbers strictly as fixed-$k_\star \eta_f = 20.0$ snapshots only.
3. **Corrected $\Psi^{(2)}$ resonance condition ($|\bar{u} \pm \bar{v}| = 1$):**
   - Added exact SymPy antiparallel check (`p = k1 - k2`, `k1 > k2`) in `submission/derive_newtonian_2nd_order.py` (confirming identical `O(eta^-1) = 0`, `O(eta^-2) cos((k1-k2)eta/sqrt(3)) = +18`, `cos((k1+k2)eta/sqrt(3)) = -18`).
   - Extended `certify_collinear_psi2_resonance()` in `submission/arb_sigw_kernels.py` to test parallel `(0.5, 0.5)` (`1.000706`), `(0.8, 0.2)` (`1.001278`), antiparallel `(1.5, 0.5)` (`1.001546`), `(2.0, 1.0)` (`0.998313`), and non-collinear controls `(1.0, 1.0)` and `(1.2, 0.8)` (`max_collinear_slope_rel_err = 0.001687`).
   - Updated `E10` in `submission/verify_primary_sources.py`, `proof.md`, `README.md`, `submission/usr_accuracy_map.py`, `submission/tamper_suite.py`, `verify.sh`, `trace/events.jsonl` (`seq: 13`), and live issue `#9159`.
4. **Re-verification:** Rebuilt `manifest.json` (`21 files`) and executed double-run `verify.sh` + fresh remote clean-clone replay on a single-core CPU compute node.
