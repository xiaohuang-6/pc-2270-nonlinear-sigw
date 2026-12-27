# PC-002270: Nonlinear Horizon-Reentry Corrections to Scalar-Induced Gravitational Waves

This repository contains a self-contained, independently reproducible **partial result** on Physics Commons problem **PC-002270** (*Nonlinear horizon-reentry corrections to scalar-induced gravitational-wave spectra*, `cosmology`, `partially_resolved`).

All claims are backed by:
- First-principles SymPy general-relativistic derivations of 0th-, 1st-, and 2nd-order Einstein and radiation-fluid ($w = c_s^2 = 1/3$) equations in conformal Newtonian gauge (`submission/derive_newtonian_2nd_order.py`).
- Outward-rounded `python-flint` Arb/ACB ball certifications and 80-digit exact analytic $\mathrm{Si}/\mathrm{Ci}$ evaluations of published second- and third-order SIGW kernels, gauge-cancellation identities, and Harada–Yoo–Kohri superhorizon correlators (`submission/arb_sigw_kernels.py`).
- Exact symbolic and line-by-line primary-source verification across eight open-access arXiv papers (`submission/verify_primary_sources.py`, auditing 10 findings `E1`–`E10`, with 14/14 literal LaTeX source substring checks recorded separately against local primary-source downloads that are not redistributed here).
- A zero-dependency ISO C++17 FLRW-factored exact-GR 1D spherically symmetric Misner–Sharp solver (`submission/misner_sharp_1d.cpp`) benchmarked against linear cosmological perturbation theory and Table I of arXiv:2512.21151.
- A zero-dependency ISO C++17 3D periodic pseudo-spectral solver (`submission/reentry_3d_spectral.cpp`) comparing linear scalar propagation + quadratic tensor source against nonlinear 2nd-order metric/fluid evolution and the full 4-channel 3rd-order tensor source $S_{lm,1\dots4}^{(3)}$ on the same nonperturbative USR curvature ensemble $\zeta(\mathbf{x}) = -\mu \ln|1 - \zeta_g(\mathbf{x})/\mu|$.
- A diagnostic synthesis across USR transition profiles, lognormal spectral widths, 1D Misner–Sharp benchmarks, and monochromatic scalar-only kernels (`submission/usr_accuracy_map.py`, explicitly recording the Revision-1 withdrawal of linear-scalar-propagation reentry accuracy bounds and `I_2 I_4` refutation claims), deterministic SHA-256 manifest (`submission/build_manifest.py`), and a 16/16 adversarial tamper suite (`submission/tamper_suite.py`).

## Reproduction

Requirements: Python 3.11+ with `sympy`, `mpmath`, `numpy`, and `python-flint`; `g++` with C++17 support.

```bash
bash verify.sh
```

`verify.sh` compiles both C++17 solvers in a temporary directory with `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, regenerates all JSON certificates under `data/`, rebuilds `manifest.json`, runs all 16/16 adversarial tamper tests, confirms `PYC_COUNT=0`, and prints a single deterministic JSON summary line identical to `check_output.txt`.

## Scope and Licensing

- Classification: **partial result**. This work certifies analytic/algebraic/Arb results, exact-GR 1D Misner–Sharp horizon reentry, and 3D weakly nonlinear pseudo-spectral 4-channel $h^{(3)}$ reentry, but does **not** perform full nonperturbative 3+1D BSSN numerical relativity with lattice inflationary $\delta N$ initial data and full $O(A_\zeta^3)$ $\langle h^{(2)} h^{(4)} \rangle$ metric-sector tensor cross-correlators.
- No copyrighted arXiv tarballs or `.tex` source files are redistributed in this repository.
- Code is licensed under **Apache-2.0**; prose and generated data artifacts are licensed under **CC BY 4.0** (see [LICENSE](LICENSE)).

## Layout

- **Revision 1 withdrawals (addressing review comment `8106489340`):** (1) Previously stated USR and width accuracy bounds (`1% / 5% / 10%` columns) for linear scalar propagation during horizon reentry are **withdrawn** (the `2.22e-3` sharp-USR and `8.00e-4` USR–CR–SR values were merely `0.02 * mu^2` from expanding the shared primordial log map, and the remaining 3D `<h3 h3>`-only values omit `<h2 h4>` and give a positive shift at `A_zeta = 1e-2`, opposite in sign to full-GR suppression in `arXiv:2612.13345v1`). (2) Claims that the sign of `I_2 I_4` refutes `arXiv:2209.12404v2` or explains full-GR peak suppression are **withdrawn** (our own table gives `+2.13` at the dominant peak `k/k* = 1.15` and positive values across `k/k* = 1.7–2.9`; a scalar-only monochromatic subset cannot fix the sign of full `<h2 h4>` or SNR; and `arXiv:2209.12404v2` explicitly noted it did not compute that term and only predicted its effect).
- `proof.md` — Complete derivations, certified numerical tables, solver diagnostics, explicit Revision-1 withdrawal notes, and 10 primary-source findings.
- `log.md` — Chronological discovery, bug-fix, and verification log.
- `verify.sh` — Self-contained deterministic end-to-end verification script.
- `check_output.txt` — Captured reference output of `verify.sh`.
- `manifest.json` — Deterministic SHA-256 manifest of tracked repository files.
- `trace/events.jsonl` — Redacted trajectory trace (`pc-trace/1`).
- `submission/` — Source scripts and C++17 solvers.
- `data/` — Certified JSON outputs regenerated deterministically by `verify.sh`.
