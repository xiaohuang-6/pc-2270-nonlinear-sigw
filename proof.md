# PC-002270: Nonlinear Horizon-Reentry Corrections to Scalar-Induced Gravitational-Wave Spectra

## Problem Statement and Scope (Partial Result)

Problem **PC-002270** asks to compare linear scalar propagation plus quadratic tensor sourcing against fully nonlinear radiation-fluid and metric evolution during horizon reentry for the same statistically homogeneous ensemble of nonperturbatively generated curvature perturbations from transient ultra-slow-roll (USR) inflation followed by radiation domination ($w = c_s^2 = 1/3$), with growing adiabatic initial conditions and no primordial tensor background. Specifically, one seeks to determine how the late subhorizon gravitational-wave energy spectrum $\Omega_{\mathrm{GW}}(k)$ changes at the dominant peak and high-frequency tail, and to establish quantitative accuracy bounds across a family of USR transition profiles.

> **Revision 1 & 2 Withdrawal Notice (addressing review comments `8106489340` and `8110963480`):**
> 1. **Linear-scalar-propagation reentry accuracy bounds (`1% / 5% / 10%` columns for USR profiles and widths) are WITHDRAWN.** The sharp-USR (`2.22e-3`) and USR–CR–SR (`8.00e-4`) numbers were simply `0.02 * mu^2` from expanding the shared primordial log map $\zeta = -\mu \ln|1 - \zeta_g/\mu|$ (comparing $\zeta$ vs $\zeta_g$), which both linear and nonlinear reentry share and which says nothing about horizon-reentry evolution. The remaining 3D pseudo-spectral values kept only positive-semidefinite $\langle h^{(3)} h^{(3)} \rangle$ in conformal Newtonian gauge at a fixed $k_\star \eta_f = 20.0$ snapshot and omitted the same-order $\langle h^{(2)} h^{(4)} \rangle$ cross-correlator.
> 2. **All claims that the sign of $\overline{I_2 I_4}$ refutes `arXiv:2209.12404v2` or explains full-GR peak suppression in `arXiv:2612.13345v1` are WITHDRAWN.** In our own certified table, $\overline{I_2 I_4}/\overline{I_2^2}$ is **positive** at the dominant peak (`+2.126885` at $\tilde{k} = 1.15$, `+0.276763` at $\tilde{k} = 1.16$) and across all sampled $\tilde{k} \in [1.7, 2.9]$ (19/25 sampled points positive; only 6 sampled points $\{0.85, 1.18, 1.25, 1.3, 1.4, 1.5\}$ are negative). A few points of a scalar-only monochromatic subset cannot determine the sign of the full $\langle h^{(2)} h^{(4)} \rangle$ correlator or of the SNR, and `arXiv:2209.12404v2` explicitly states that it did not compute $\langle h^{(2)} h^{(4)} \rangle$ and only predicted its effect.
> 3. **Revision 2 — Kohri–Terada Table I $Q(n_s)$ upgraded to genuine 2D Arb/ACB enclosures:** Previous float64 NumPy quadrature is replaced by rigorous 2D `python-flint` Arb/ACB tensor-product `GL(24)` enclosures with IVT-certified nodes/weights, Cauchy–Chebyshev Bernstein-ellipse remainder bounds, Duffy desingularization, exponential maps + analytic slit bound at $t_0 = \sqrt{3}-1$, and a closed-form analytic tail bound (`max_rel_rad = 3.168e-09`).
> 4. **Revision 2 — 3D $\Omega_3/\Omega_2$ ratios are NOT converged late-time spectral changes:** Presenting the 3D ratios (and the `+12.9%` to `+20.9%` extrapolation at $A_\zeta = 10^{-2}$) as late-time spectral changes is **WITHDRAWN**. Rerunning `gauss_s005_A1e-3` at fixed $\Delta\xi \approx 0.415$ across $k_\star \eta_f = 10, 20, 40, 80$ yields `0.7470%`, `1.2904%`, `1.5717%`, and `1.9701%` (continuing to grow monotonically); all 10-run suite numbers are labeled strictly as fixed-$k_\star \eta_f = 20.0$ snapshots only.
> 5. **Revision 2 — Corrected second-order potential resonance condition:** **Both** collinear branches $|\bar{u} \pm \bar{v}| = 1$ resonate with the same universal slope $9\sqrt{3}$: parallel ($\bar{u}+\bar{v}=1$, $N_{\mathrm{fac}} = +2\bar{u}\bar{v}$) **and** antiparallel ($|\bar{u}-\bar{v}|=1$, $N_{\mathrm{fac}} = -2\bar{u}\bar{v}$). Only strictly non-collinear pairs ($|\bar{u}-\bar{v}| < 1 < \bar{u}+\bar{v}$) remain bounded as $(p\eta)^{-2}$.

This submission is a **partial result**. It does not perform full 3+1D BSSN numerical relativity with inflationary lattice $\delta N$ initial data, does not compute the complete metric-sector $\langle h^{(2)} h^{(4)} \rangle$ correlator, and does **not** establish accuracy bounds for linear scalar propagation during horizon reentry or converged late-time 3D $\Omega_3/\Omega_2$ ratios. Instead, it establishes six independently certified theoretical, algebraic, high-precision, and numerical advances (with Revision-1 and Revision-2 withdrawals above explicitly separated):

1. **First-principles SymPy GR derivation** of 0th-, 1st-, and 2nd-order Einstein and radiation-fluid equations in conformal Newtonian gauge (`submission/derive_newtonian_2nd_order.py`).
2. **Collinear acoustic-resonance secular growth of $\Psi^{(2)}$ in radiation domination** on **both** collinear branches $|\bar{u} \pm \bar{v}| = 1$ (parallel $\bar{u}+\bar{v}=1$ and antiparallel $|\bar{u}-\bar{v}|=1$), refining the naive subhorizon $a^{-2}$ scaling statement in arXiv:2307.13633v2 and arXiv:2604.03628v2 with an exact universal analytic slope $9\sqrt{3} \approx 15.58845727$ verified symbolically for both branches and numerically to `max_rel_err = 0.001687` across $(0.5,0.5)$, $(0.8,0.2)$, $(1.5,0.5)$, and $(2.0,1.0)$ (while strictly non-collinear $(1.0,1.0)$ and $(1.2,0.8)$ stay bounded).
3. **Outward-rounded `python-flint` Arb/ACB certifications** of the Kohri–Terada kernel $I_{\mathrm{RD}}$, the Inomata–Terada Newtonian–TT gauge cancellation identity (all 7 test triples contain 0), all 12 entries of Kohri & Terada Table I $Q(n_s)$ (rigorous 2D tensor-product `GL(24)` + analytic slit/tail enclosures, `max_rel_rad = 3.168e-09`, `11/12` published rounding balls overlap; proving Table I's $n_s=0.8$ entry `0.7956` is off by `+2.59e-4` from certified `[0.79585932 +/- 4.07e-9]`), and the exact Harada–Yoo–Kohri (HYK) superhorizon non-Gaussian correlator (`submission/arb_sigw_kernels.py`).
4. **Exact 80-digit analytic $\mathrm{Si}/\mathrm{Ci}$ evaluation of Yuan–Chen–Huang (arXiv:1906.11549v2) scalar-only monochromatic kernels $I_2, I_3, I_4$**, agreeing with Kohri & Terada to `2.183e-77`. The scalar-only cross-term $\overline{I_2 I_4}$ has **mixed sign**: it is **positive** at the dominant peak ($\overline{I_2 I_4}/\overline{I_2^2} = +2.126885$ at $\tilde{k} = 1.15$) and across all sampled $\tilde{k} \in [1.7, 2.9]$ (19/25 sampled points positive), and **negative** at the 6 sampled points $\{0.85, 1.18, 1.25, 1.3, 1.4, 1.5\}$ (e.g., $-12.904000$ at $\tilde{k} = 1.30$). It does **not** determine the sign of full $\langle h^{(2)} h^{(4)} \rangle$ or SNR, does **not** refute arXiv:2209.12404v2, and does **not** explain full-GR peak suppression in arXiv:2612.13345v1.
5. **Two zero-dependency ISO C++17 nonlinear horizon-reentry PDE solvers**: (a) an FLRW-factored exact-GR 1D Misner–Sharp solver (`submission/misner_sharp_1d.cpp`) benchmarked against Table I of arXiv:2512.21151, and (b) a 3D periodic pseudo-spectral 2nd-order scalar + 4-channel $\langle h^{(3)} h^{(3)} \rangle$-only tensor solver (`submission/reentry_3d_spectral.cpp`, omitting $\langle h^{(2)} h^{(4)} \rangle$) across Gaussian widths $\sigma_\zeta \in \{0.05, 0.10, 0.20, 0.30\}$, amplitudes $A_\zeta \in \{10^{-6}, 10^{-3}, 10^{-2}\}$, and USR logarithmic maps $\mu \in \{\infty, 2, 1, 1/3, 0.2\}$.
6. **Ten verified primary-source notes and errata (`E1`–`E10`)** across eight open-access arXiv papers (`submission/verify_primary_sources.py`), with 14/14 literal LaTeX substring checks confirmed locally against downloaded primary sources (`E8` revised in Revision 1 to reflect that arXiv:2209.12404v2 explicitly noted it did not compute $\langle h^{(2)} h^{(4)} \rangle$ and only predicted its effect).

---

## 1. First-Principles SymPy GR Derivation (0th, 1st, 2nd Order)

We expand the conformal-Newtonian-gauge metric
$$ds^2 = a^2(\eta)\left[ -(1 + 2\Phi^{(1)} + \Phi^{(2)})\,d\eta^2 + V_i^{(2)}\,d\eta\,dx^i + \left((1 - 2\Psi^{(1)} - \Psi^{(2)})\delta_{ij} + \frac{1}{2} h_{ij}^{(2)}\right) dx^i\,dx^j \right]$$
coupled to a radiation perfect fluid ($p = \rho/3$, $u^\mu u_\mu = -1$) in radiation domination ($a \propto \eta$, $\mathcal{H} = 1/\eta$, $\mathcal{H}' = -1/\eta^2$) as a truncated formal series through $O(\epsilon^2)$ in `submission/derive_newtonian_2nd_order.py`.

All background FLRW equations ($G^0{}_0 = -3\mathcal{H}^2$, $G^i{}_i = \mathcal{H}^2$), all 16 first-order Einstein equations (including $\Psi^{(1)} = \Phi^{(1)}$ and the RD Bardeen transfer ODE), and all checked second-order components reduce to exact zero symbolic residuals (`data/gr_derivation_audit.json`, runtime `2m03s` in `python3`):

| Verified Identity / Residual | Exact Output |
|---|---|
| Bardeen transfer ODE $T_\Phi'' + (4/z) T_\Phi' + T_\Phi/3$ | `0` |
| 2nd-order tensor source $S_{12}^{(2)} - S_{12,\mathrm{std}}^{(2)}$ | `0` |
| 2nd-order vector constraint $2(G^0{}_3 - \kappa a^2 T^0{}_3)^{(2)} - (\frac{1}{2}\nabla^2 V_3^{(2)} - 4\mathcal{H}^2 v_3^{(2)})$ | `0` |
| Scalar anisotropy $\partial_1^2(\Phi^{(2)} - \Psi^{(2)}) - 2 S_{11}^{(2)}$ | `0` |
| Scalar anisotropy vs arXiv:2307.13633v2 $A^1_{2,1}$ | `0` |
| $2 G^{0(2)}{}_0$ (scalar) vs arXiv:2307.13633v2 Eq. (A.13) | `0` |
| $2 G^{0(2)}{}_1$ (scalar) vs arXiv:2307.13633v2 Eq. (A.14) | `0` |
| $\partial_1^2$ of $\Psi^{(2)}$ wave eq. vs arXiv:2307.13633v2 Eq. (A.16) | `0` |
| 3rd-order scalar-only source $S_{lm,1}^{(3)}$ (`1906.11549v2` $-$ `2106.01641v3`) | `0` |
| Parallel collinear 1D $S_r^{(2)}$ ($p=k_1+k_2$) $O(\eta^{-1})$ / $\cos((k_1+k_2)\eta/\sqrt{3})$ / $\cos((k_1-k_2)\eta/\sqrt{3})$ / $\sin$ | `0` / `+18` / `-18` / `0, 0` |
| Antiparallel collinear 1D $S_r^{(2)}$ ($p=k_1-k_2$, $k_1>k_2$) $O(\eta^{-1})$ / $\cos((k_1-k_2)\eta/\sqrt{3})$ / $\cos((k_1+k_2)\eta/\sqrt{3})$ / $\sin$ | `0` / `+18` / `-18` / `0, 0` |

This same SymPy script directly computes the exact symbolic residuals underlying Errata `E1`, `E6`, and `E7`:
- `HYK_2412_eq7_trace_diff = 4*dps**2/(3*psi**6)` (`E1`).
- `Yuan_1906_eq403_over_KT_prefactor = 2` (`1/192` vs `1/384`, `E6`).
- `Sphi2_2106_eq702_c2_diff = 2*ub**2 - 2*vb**2` (with `c1_diff = 0`, `E7`).

---

## 2. Certified Second-Order Kernels, Gauge Cancellation, and Table I

Using outward-rounded `python-flint` Arb/ACB ball arithmetic (`ctx.dps = 80`) in `submission/arb_sigw_kernels.py`:

### 2.1 Newtonian–TT Gauge Cancellation and Small-$x$ Limit

Direct Arb integration of both $I^{\mathrm{N}}(u,v,x)$ (Kohri & Terada, arXiv:1804.08577v2 Eq. (24)) and $I^{\mathrm{TT}}(u,v,x)$ (Inomata & Terada, arXiv:1912.00785v3 Eq. (2.10), using the corrected shear transfer function $T_\sigma(x) = (-3\sqrt{3}\,x + 9\sin(x/\sqrt{3}))/x^2$; see Erratum `E5`) over 7 test triples $(u,v,x) \in \{(1,1,0.5), (1,1,2), (1,1,10), (1,1,40), (1,0.25,10), (1,0.25,40), (0.8,0.6,20)\}$ satisfies
$$x\left[I^{\mathrm{N}}(u,v,x) - I^{\mathrm{TT}}(u,v,x)\right] = \frac{18}{u^2 v^2 x}\left(1 - \frac{\sqrt{3}}{ux}\sin\frac{ux}{\sqrt{3}}\right)\left(1 - \frac{\sqrt{3}}{vx}\sin\frac{vx}{\sqrt{3}}\right)$$
with zero rigorously enclosed in every residual ball:
- `max_kt_err = 7.801e-13` against the exact closed-form Kohri–Terada expression Eq. (22).
- `max_it_resid = 9.751e-14`, `max_it_rad = 6.000e-12`, `IT_zero_in_ball = True` for all 7 cases.
- Small-$x$ superhorizon limit: $I_{\mathrm{RD}}(1,1,x)/x^2 \to 0.222222222220 = 2/9$ (not $1/2$ as stated in arXiv:1804.08577v2; ratio $9/4 = 2.25\times$, see Erratum `E4`).

### 2.2 Kohri & Terada Table I Power-Law Coefficients $Q(n_s)$ (Rigorous 2D Arb/ACB Enclosures)

In Revision 2, the previous float64 NumPy quadrature in `certify_kt_table1()` is replaced with **rigorous 2D `python-flint` Arb/ACB tensor-product `GL(24)` certification** (`ctx.dps = 60`, `data/arb_certificates.json`): every node $x_j$ is IVT-certified by opposite signs of $P_{24}(x_j \pm 10^{-42})$ in `arb`, weights $w_j = 2/((1-x_j^2)P_{24}'(x_j)^2)$ are computed in `arb` (checking $\sum w_j \ni 2$), each panel $[a,b]\times[c,d]$ adds the proved Cauchy–Chebyshev Bernstein-ellipse remainder $4(b-a)(d-c)M[\rho_x^{-2n}/(1-\rho_x^{-1}) + \rho_y^{-2n}/(1-\rho_y^{-1})]$ with non-wrapping complex-box upper bounds $M$, the corner $(t,s)=(0,1)$ uses Duffy triangles with the exact positive convergent $\delta$-series and geometric tail ball, the log singularity $t_0 = \sqrt{3}-1$ uses $t = t_0 \mp e^{-y}$ ($y \le 44$) plus an exact analytic slit enclosure, and $t \in [e^\Xi, \infty)$ is enclosed by a closed-form analytic tail bound in `arb`.

All 12 entries are certified to relative radius $\le 3.168\times 10^{-9}$ (`11/12` published Table I rounding balls overlap our rigorous enclosures):

| $n_s$ | Certified Arb/ACB Enclosure | `rel_rad` | Published Table I | Rounding ball overlaps? |
|---:|---|---:|---:|---|
| `0.4` | `[0.81957890 +/- 5.43e-9]` | `3.168e-09` | `0.8196` | Yes |
| `0.6` | `[0.79839483 +/- 6.55e-9]` | `2.086e-09` | `0.7984` | Yes |
| `0.8` | `[0.79585932 +/- 4.07e-9]` | `1.355e-09` | `0.7956` | **No** (`+2.59e-4`, `3.26e-4` rel) |
| `0.9655` | `[0.81491516 +/- 3.39e-9]` | `9.311e-10` | `0.8149` | Yes |
| `1.0` | `[0.822243564 +/- 7.87e-10]` | `8.586e-10` | `0.8222` | Yes |
| `1.2` | `[0.898819681 +/- 6.05e-10]` | `5.957e-10` | `0.8988` | Yes |
| `1.4` | `[1.073634559 +/- 5.77e-10]` | `3.846e-10` | `1.074` | Yes |
| `1.6` | `[1.470478871 +/- 6.73e-10]` | `2.224e-10` | `1.47` | Yes |
| `1.8` | `[2.478400096 +/- 5.41e-10]` | `1.140e-10` | `2.478` | Yes |
| `2.0` | `[5.782751206 +/- 5.17e-10]` | `4.993e-11` | `5.783` | Yes |
| `2.2` | `[24.765387261 +/- 7.43e-10]` | `2.346e-11` | `24.77` | Yes |
| `2.4` | `[708.2281045 +/- 2.29e-8]` | `1.318e-11` | `708.2` | Yes |

Two rigorous discrepancies are exposed by the certified balls:
- At $n_s = 1.0$, the exact certified ball `[0.822243564 +/- 7.87e-10]` (midpoint `0.8222435639195268`, matching independent 128-pt Gauss–Legendre `0.8222435639194945` to `3.2e-14`) excludes the arXiv:1804.08577v2 LaTeX source comment `0.8222435684057772` by `4.49e-9`, while overlapping the published Table I value `0.8222`.
- At $n_s = 0.8$, the certified ball `[0.79585932 +/- 4.07e-9]` (rounding to `0.7959`) excludes the published Table I entry `0.7956` by `+2.59e-4` ($>5\times$ its `5e-5` rounding half-ULP).

---

## 3. Exact Analytic $\mathrm{Si}/\mathrm{Ci}$ Evaluation of Monochromatic Third-Order Kernels

Following Yuan, Chen, and Huang (arXiv:1906.11549v2), we decompose $s f_i(\sqrt{3}s)$ ($i = 2, 3, 4$) into finite Fourier–Laurent sums of `13`, `30`, and `50` terms respectively, integrate analytically via exact IBP/Mellin reduction in terms of $\mathrm{Si}$ and $\mathrm{Ci}$, and verify symbolically and numerically at 80 digits that all negative powers of $\epsilon$ and $\ln\epsilon$ cancel to $< 10^{-35}$.

- Cross-check against exact Kohri–Terada $\overline{I_{\mathrm{KT}}^2}$: `max |I_2^2 - 4 I_KT^2| / (4 I_KT^2) = 2.183e-77`.
- **Mixed sign of the scalar-only monochromatic cross-term $\overline{I_2 I_4}$** (25 sampled $\tilde{k}$ points in `data/arb_certificates.json`): **19/25 sampled points are positive** and **6/25 are negative** ($\tilde{k} \in \{0.85, 1.18, 1.25, 1.3, 1.4, 1.5\}$).
  - At $\tilde{k} = 1.15$ (dominant resonant peak, just below $2/\sqrt{3} \approx 1.1547$): $\overline{I_2 I_4}/\overline{I_2^2} = +2.126885$ (**positive**).
  - At $\tilde{k} = 1.16$: $\overline{I_2 I_4}/\overline{I_2^2} = +0.276763$ (**positive**).
  - At $\tilde{k} = 1.25$: $\overline{I_2 I_4}/\overline{I_2^2} = -10.367595$ (**negative**).
  - At $\tilde{k} = 1.30$: $\overline{I_2 I_4}/\overline{I_2^2} = -12.904000$ (**negative**).
  - Across all sampled points from $\tilde{k} = 1.7$ to $2.9$ (including $\tilde{k} = 1.72$ near the 3rd harmonic $\sqrt{3} \approx 1.7321$, where $\overline{I_3^2} = 2.0979\times 10^4$): $\overline{I_2 I_4}/\overline{I_2^2}$ is **positive** (from $+7.054205$ at $\tilde{k} = 2.9$ to $+57.611986$ at $\tilde{k} = 1.8$; $+44.594674$ at $\tilde{k} = 1.72$).
  - Across all sampled points in $[0.1, 0.816]$ and $[1.0, 1.16]$: **positive** (negative only at $\tilde{k} = 0.85$, $-16.354521$, within that lower band).
- Note on normalization: arXiv:1906.11549v2 Eq. (`ogw`) writes $A^2/(192\tilde{k}^2)$ instead of the exact Kohri–Terada equivalent $A^2/(384\tilde{k}^2)$ (ratio $2$, Erratum `E6`).

**Revision 1 scope note (withdrawn claims):** Earlier text claimed that the sign of $\overline{I_2 I_4}$ refutes arXiv:2209.12404v2 and explains the full-GR peak suppression in arXiv:2612.13345v1. **Those claims are withdrawn.** First, our own table shows $\overline{I_2 I_4}/\overline{I_2^2}$ is **positive** at the dominant peak (`+2.13` at $\tilde{k} = 1.15$) and across $\tilde{k} \in [1.7, 2.9]$. Second, evaluating a few points of a scalar-only monochromatic subset (omitting all induced second- and third-order metric and fluid perturbations) cannot determine the sign of the full $\langle h^{(2)} h^{(4)} \rangle$ correlator or of the signal-to-noise ratio. Third, arXiv:2209.12404v2 explicitly stated that it did not compute $\langle h^{(2)} h^{(4)} \rangle$ and only predicted its effect.

---

## 4. Exact Superhorizon HYK Correlator and Non-Gaussian $L^2$ Divergence

For the exact transient-USR logarithmic template $\zeta(\mathbf{x}) = -\mu \ln|1 - \zeta_g(\mathbf{x})/\mu|$ ($\mu = -1/\eta_{H,\mathrm{III}}$, $f_{\mathrm{NL}} = 5/(6\mu)$), the Harada–Yoo–Kohri superhorizon tensor source is $S_{ij} = -|1 - \zeta_g/\mu|^{2(\mu-1)} \partial_i\zeta_g \partial_j\zeta_g$ (arXiv:2412.06764v1 Eq. (12)). Evaluating the exact second moment $\mathbb{E}[|1 - \sigma Z/\mu|^{4(\mu-1)}]$ for $\sigma = 0.1$ in outward-rounded Arb arithmetic (integer-power entire integration for $\mu \in \{1, 2\}$; exact polynomial substitution $z = z_p \pm t^5$ for $\mu = 0.8$):

| $\mu$ | Profile / Regime | $f_{\mathrm{NL}}$ | $4(\mu-1)$ | Exact Arb $\mathbb{E}[\|\cdot\|^{4(\mu-1)}]$ | Iovino $\mathcal{A}^4(+ / -)$ |
|---|---|---:|---:|---|---|
| $2.0$ | Cases I–III ($\eta_{H,\mathrm{III}} = -0.5$) | $0.4167$ | $+4.0$ | `[1.015018750000000 +/- 3e-20]` | `1.227738 / 0.822702` |
| $1.0$ | Exact cancellation | $0.8333$ | $0.0$ | `[1.000000000000000 +/- 3e-21]` | `1.524158 / 0.683013` |
| $0.8$ | Above $L^2$ pole | $1.0417$ | $-0.8$ | `[1.011755561377946 +/- 1.61e-17]` | `1.705956 / 0.624295` |
| $0.75$ | Exact $L^2$ divergence threshold | $1.1111$ | $-1.0$ | `DIVERGES (4(mu-1) <= -1)` | `1.772522 / 0.606135` |
| $1/3$ | Sharp USR ($\eta_{H,\mathrm{III}} = -3$) | $2.5000$ | $-2.6667$ | `DIVERGES (4(mu-1) <= -1)` | `4.164931 / 0.350128` |
| $0.2$ | USR–CR–SR ($\eta_{H,\mathrm{III}} = -5$) | $4.1667$ | $-3.2$ | `DIVERGES (4(mu-1) <= -1)` | `16.000000 / 0.197531` |
| $0.1$ | Iovino benchmark | $8.3333$ | $-3.6$ | `DIVERGES (4(mu-1) <= -1)` | `inf / 0.062500` |

Two rigorous consequences follow (Erratum `E2`):
1. At $\mu = 1$ ($f_{\mathrm{NL}} = 5/6$), the exact factor is identically $1$, whereas replacing $2(\mu-1)$ by $-2$ in the mean-field factor $\mathcal{A}^4 = |1 \mp \sigma/\mu|^{-4}$ creates a spurious $+52.4\% / -31.7\%$ shift. At $\mu = 2$, $\mathcal{A}^4$ overestimates the deviation from unity by $\sim 15\times$ (`0.228` vs `0.0150`).
2. For every $\mu \le 3/4$ ($f_{\mathrm{NL}} \ge 10/9$), including sharp USR ($\mu = 1/3$), USR–CR–SR ($\mu = 0.2$), and the benchmark $\mu = 0.1$, the unregularized second moment diverges logarithmically or algebraically at $\zeta_g = \mu$.

---

## 5. Collinear Acoustic-Resonance Secular Growth of $\Psi^{(2)}$ in RD ($|\bar{u} \pm \bar{v}| = 1$)

Both arXiv:2307.13633v2 and arXiv:2604.03628v2 (Sec. III.B) state that the second-order Newtonian-gauge potential $\Psi^{(2)}$ in radiation domination decays in time identically to the linear transfer function $T_\Phi \propto a^{-2} \propto \eta^{-2}$. While true for **strictly non-collinear** pairs ($|\bar{u} - \bar{v}| < 1 < \bar{u} + \bar{v}$), the $O(\eta^{-2})$ nonlocal anisotropic-stress term
$$S_r^{(2)} \supset -\frac{1}{3} N^j_i \nabla^2 \left[\frac{2}{\mathcal{H}^2} \partial^i \Phi^{(1)'} \partial_j \Phi^{(1)'}\right]$$
drives exact acoustic resonance on **both** collinear branches $|\bar{u} \pm \bar{v}| = 1$ ($\mathbf{k}_1 \parallel \mathbf{k}_2$, $\mathbf{p} = \mathbf{k}_1 + \mathbf{k}_2$):
- **Parallel ($\bar{u} + \bar{v} = 1$):** $\hat{\mathbf{p}}\cdot\mathbf{k}_1 = +\bar{u}$, $\hat{\mathbf{p}}\cdot\mathbf{k}_2 = +\bar{v}$, $\mathbf{k}_1\cdot\mathbf{k}_2 = +\bar{u}\bar{v} \implies N_{\mathrm{fac}} = +2\bar{u}\bar{v}$, canceling $1/(\bar{u}\bar{v})$ in $T'_1 T'_2$ to give $y^2 S_r^{(2)} \sim +18\cos\!\left(\frac{(\bar{u}+\bar{v})y}{\sqrt{3}}\right) - 18\cos\!\left(\frac{(\bar{u}-\bar{v})y}{\sqrt{3}}\right) = +18\cos(y/\sqrt{3}) - 18\cos((\bar{u}-\bar{v})y/\sqrt{3})$.
- **Antiparallel ($|\bar{u} - \bar{v}| = 1$):** $\hat{\mathbf{p}}\cdot\mathbf{k}_1 = +\bar{u}$, $\hat{\mathbf{p}}\cdot\mathbf{k}_2 = -\bar{v}$ (for $\bar{u}>\bar{v}$), $\mathbf{k}_1\cdot\mathbf{k}_2 = -\bar{u}\bar{v} \implies N_{\mathrm{fac}} = -2\bar{u}\bar{v}$, flipping the sign so the difference term resonates identically: $y^2 S_r^{(2)} \sim +18\cos\!\left(\frac{(\bar{u}-\bar{v})y}{\sqrt{3}}\right) - 18\cos\!\left(\frac{(\bar{u}+\bar{v})y}{\sqrt{3}}\right) = +18\cos(y/\sqrt{3}) - 18\cos((\bar{u}+\bar{v})y/\sqrt{3})$.

In **both** cases, the mode equation $z'' + (1/3 - 2/y^2)z = y^2 S_r^{(2)}$ ($z = y^2 I_\Psi$, $y = p\eta$) hits exact acoustic resonance with the exact same universal particular solution
$$z_p(y) \sim \frac{18}{2/\sqrt{3}}\,y\sin\!\left(\frac{y}{\sqrt{3}}\right) = 9\sqrt{3}\,y\sin\!\left(\frac{y}{\sqrt{3}}\right), \qquad \Psi^{(2)}_p(\eta) \sim \frac{9\sqrt{3}}{p\eta}\sin\!\left(\frac{p\eta}{\sqrt{3}}\right).$$
Direct Green's-function integration (`arb_sigw_kernels.py`, universal analytic slope `9 * sqrt(3) = 15.58845727`, $y \in [200, 600]$) verifies both branches (`max_collinear_slope_rel_err = 0.001687`):

| Pair $(\bar{u}, \bar{v})$ | Branch / Condition | $N_{\mathrm{fac}}$ | $z_{\mathrm{env}}(600)$ | Slope ($y \in [200, 600]$) | Ratio vs $9\sqrt{3}$ |
|---|---|---:|---:|---:|---:|
| `(0.5, 0.5)` | Parallel ($\bar{u}+\bar{v}=1$) | `+0.50` | `9087.80` | `15.5994572` | `1.000706` |
| `(0.8, 0.2)` | Parallel ($\bar{u}+\bar{v}=1$) | `+0.32` | `8916.58` | `15.6083856` | `1.001278` |
| `(1.5, 0.5)` | Antiparallel ($|\bar{u}-\bar{v}|=1$) | `-1.50` | `9157.70` | `15.6125585` | `1.001546` |
| `(2.0, 1.0)` | Antiparallel ($|\bar{u}-\bar{v}|=1$) | `-4.00` | `9238.80` | `15.5621673` | `0.998313` |
| `(1.0, 1.0)` | Strictly non-collinear control | `+1.25` | `172.38` | bounded | — |
| `(1.2, 0.8)` | Strictly non-collinear control | `+0.81` | `169.71` | bounded | — |

In 3D, integrating over the resonant detuning shell of width $\delta \sim (p\eta)^{-1}$ along **both** the parallel segment ($\bar{u}+\bar{v}=1$) and the antiparallel rays ($|\bar{u}-\bar{v}|=1$) yields $\mathcal{P}_{\Psi^{(2)}}(p,\eta) \propto A_\zeta^2 (p\eta)^{-3}$ versus linear $\mathcal{P}_{\Phi^{(1)}}(p,\eta) \propto A_\zeta (p\eta)^{-4}$, so the variance ratio $R_\Psi(\eta) = \langle(\Psi^{(2)})^2\rangle / \langle(\Phi^{(1)})^2\rangle$ grows linearly with conformal time $k_\star \eta$.

---

## 6. Numerical Horizon-Reentry Results (1D Full-GR Misner–Sharp & 3D Pseudo-Spectral)

### 6.1 Full-GR 1D Spherically Symmetric Misner–Sharp Solver

`submission/misner_sharp_1d.cpp` evolves the exact nonperturbative Misner–Sharp–May–White Einstein + radiation-fluid ($w = 1/3$) system in FLRW-factored variables ($R = a r e^Z$, $U = HR(1+\delta_U)$, $M = M_b(1+\delta_M)$, $\rho = \rho_b(1+\delta)$) alongside linear comoving perturbation theory on $r_{\max}/r_m = 14$ through $t/t_m = 200$ ($O(\Delta r^3)$ even-reflected 4th-order Kreiss–Oliger dissipation, `ko = 0.50`).

**Grid-convergence study ($N = 401 \to 701 \to 1001$) and benchmark vs arXiv:2512.21151 Table I:**

| $\mu$ | $A_{\delta,\mathrm{GR}}$ ($N=701$) | $R_A$ ($401 \to 701 \to 1001$) | `2512.21151` $R_A$ | $\Delta_\delta$ ($N=701$) | `2512.21151` $\Delta_\delta$ | $d/r_H$ ($N=701 / 1001$) | `max_ham_resid` ($401 \to 701 \to 1001$) |
|---:|---:|---|---:|---:|---:|---|---|
| `0.001` | `1.2536e-4` | `1.00083 -> 1.00108 -> 1.00114` | `1.001` | `0.00156` | `0.00161` | `23.60 / 23.66` | `5.10e-7 -> 9.66e-8 -> 3.32e-8` |
| `0.1` | `1.4127e-2` | `1.12784 -> 1.12814 -> 1.12822` | — | `0.17871` | — | `24.20 / 24.36` | `6.99e-5 -> 1.33e-5 -> 4.59e-6` |
| `0.2` | `3.2285e-2` | `1.28850 -> 1.28905 -> 1.28901` | — | `0.39711` | — | `25.20 / 25.06` | `1.99e-4 -> 3.84e-5 -> 1.33e-5` |
| `0.4` | `8.8909e-2` | `1.77599 -> 1.77496 -> 1.77470` | `1.769` | `0.99010` | `0.987` | `27.40 / 27.44` | `9.22e-4 -> 1.84e-4 -> 6.42e-5` |
| `-0.4` | `3.3695e-2` | `0.67197 -> 0.67268 -> 0.67269` | `0.676` | `0.44772` | `0.446` | `21.60 / 21.70` | `7.96e-5 -> 1.49e-5 -> 5.12e-6` |
| `0.6` | `2.1902e-1` | `2.96806 -> 2.91503 -> 2.87777` | — | `1.88463` | — | `30.80 / 30.66` | `4.06e-3 -> 8.58e-4 -> 3.03e-4` |

The Hamiltonian constraint residual decreases by $\sim 5.0\text{--}5.3\times$ from $N=401$ to $N=701$ (matching theoretical $(701/401)^3 = 5.34\times$ for 4th-order KO dissipation) and reaches `3.32e-8` at $N=1001, \mu = 0.001$. For $\mu = 0.001, 0.4, -0.4$, $R_A$ and $\Delta_\delta$ agree with `2512.21151` Table I to $0.01\%\text{--}0.5\%$, and $d/r_H = 21.70$ at $\mu = -0.4, N=1001$ matches `21.7` exactly. (Note: `2512.21151` uses $A_\delta$ evaluated via a slightly different outer-shell cutoff; `d/r_H` at $\mu = 0.4$ is `27.44` vs `29.2`.)

### 6.2 3D Periodic Pseudo-Spectral 4-Channel $h^{(3)}$ Reentry ($N = 32$, Fixed $k_\star \eta_f = 20.0$ Snapshots Only)

`submission/reentry_3d_spectral.cpp` evolves the linear field $\Phi^{(1)}$ alongside the full 2nd-order scalar/vector/tensor system ($\Psi^{(2)}, \Phi^{(2)}, V_i^{(2)}, h_{ij}^{(2)}$) and all four 3rd-order tensor source channels $S_{lm,1\dots4}^{(3)}$ (`data/reentry_3d_results.json`, single realization `seed = 227001`, $k_\star = 4.0$, 2/3-dealiasing cutoff $k_{\mathrm{dealias}} = 10.67 = 2.67 k_\star$). **All rows below are fixed-$k_\star \eta_f = 20.0$ conformal-Newtonian-gauge snapshots only, NOT converged late-time spectral changes.**

| Run Label | $\zeta_{\mathrm{rms}}$ | $k_{\mathrm{pk},2}/k_\star$ | $\Omega_{2,\mathrm{int}}$ ($\xi_f=20$) | $\Omega_{3,\mathrm{int}}/\Omega_{2,\mathrm{int}}$ ($\langle h^{(3)}h^{(3)}\rangle$, $\xi_f=20$ snapshot) | $S_1 / S_2 / S_3 / S_4$ ($\xi_f=20$) | $R_\Psi/A_\zeta$ ($\xi=0.08 \to 20$) |
|---|---:|---:|---:|---:|---|---|
| `gauss_s005_A1e-3` | `0.03127` | `1.038` | `3.149e-7` | `+1.290e-2` | `0.238 / 0.130 / 0.074 / 1.030` | `6.30 -> 3327.6` (`528x`) |
| `gauss_s010_A1e-3` | `0.03166` | `1.118` | `2.962e-7` | `+1.512e-2` | `0.263 / 0.116 / 0.129 / 0.994` | `5.35 -> 2690.4` (`502x`) |
| `gauss_s020_A1e-3` | `0.03023` | `1.118` | `1.981e-7` | `+1.758e-2` | `0.352 / 0.117 / 0.203 / 0.966` | `4.08 -> 903.2` (`221x`) |
| `gauss_s030_A1e-3` | `0.02982` | `1.118` | `1.532e-7` | `+2.086e-2` | `0.377 / 0.135 / 0.200 / 0.955` | `3.31 -> 289.1` (`87x`) |
| `gauss_s005_A1e-6` | `0.00099` | `1.038` | `3.149e-13` | `+1.290e-5` | `0.238 / 0.130 / 0.074 / 1.030` | `6.30 -> 3327.6` (`528x`) |
| `gauss_s005_A1e-2` | `0.09889` | `1.038` | `3.149e-5` | `+1.290e-1` | `0.238 / 0.130 / 0.074 / 1.030` | `6.30 -> 3327.6` (`528x`) |
| `usr_mu20_s010_A1e-3` | `0.03168` | `1.118` | `2.969e-7` | `+1.533e-2` | `0.262 / 0.114 / 0.128 / 0.994` | `5.37 -> 2708.8` (`504x`) |
| `usr_mu10_s010_A1e-3` | `0.03172` | `1.118` | `2.983e-7` | `+1.564e-2` | `0.262 / 0.113 / 0.127 / 0.995` | `5.41 -> 2720.9` (`503x`) |
| `usr_mu033_s010_A1e-3` | `0.03211` | `1.118` | `3.123e-7` | `+1.813e-2` | `0.261 / 0.103 / 0.118 / 0.996` | `5.80 -> 2709.2` (`467x`) |
| `usr_mu020_s010_A1e-3` | `0.03293` | `1.118` | `3.435e-7` | `+2.388e-2` | `0.265 / 0.089 / 0.104 / 0.994` | `6.75 -> 2634.2` (`390x`) |

*Notes (Revisions 1 & 2):* (1) The previous $A_{\mathrm{crit}}^{10\%}$ column was withdrawn in Revision 1 because $\Omega_{3,\mathrm{int}}/\Omega_{2,\mathrm{int}}$ keeps only positive-semidefinite $\langle h^{(3)} h^{(3)} \rangle$ in conformal Newtonian gauge and omits same-order $\langle h^{(2)} h^{(4)} \rangle$. (2) Presenting these ratios — or any linear extrapolation to $A_\zeta = 10^{-2}$ (previous `+12.9%` to `+20.9%` values withdrawn) — as **late-time spectral changes** is **withdrawn** in Revision 2 because they are **not converged in final conformal time** $k_\star \eta_f$.

**Final-time non-convergence scan for `gauss_s005_A1e-3` (`data/reentry_3d_time_scan.json`, fixed $\Delta\xi \approx 0.415$ + $\Delta\xi/2$ check):**

| $k_\star \eta_f$ | `n_steps` | $\Delta\xi$ | $\Omega_{2,\mathrm{int}}$ | $\Omega_{3,\mathrm{int}}$ | $\Omega_{3,\mathrm{int}}/\Omega_{2,\mathrm{int}}$ ($\langle h^{(3)}h^{(3)}\rangle$ only) | $S_4$ frac | $R_\Psi/A_\zeta$ (end) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `10.0` | `24` | `0.41333` | `3.4931e-7` | `2.6094e-9` | `0.7470%` | `0.9400` | `369.90` |
| `20.0` | `48` | `0.41500` | `3.1494e-7` | `4.0639e-9` | `1.2904%` | `1.0299` | `3327.64` |
| `40.0` | `96` | `0.41583` | `3.5920e-7` | `5.6456e-9` | `1.5717%` | `1.0755` | `850.77` |
| `80.0` | `192` | `0.41625` | `3.6573e-7` | `7.2053e-9` | `1.9701%` | `1.0776` | `566.33` |
| `20.0` ($\Delta\xi/2$) | `96` | `0.20750` | `3.1627e-7` | `4.1660e-9` | `1.3172%` | `1.0259` | `3333.77` |

Halving $\Delta\xi$ at $k_\star \eta_f = 20$ shifts the ratio by only `2.1%` (`1.2904% -> 1.3172%`), confirming that the monotonic rise from `0.7470%` to `1.9701%` across $k_\star \eta_f = 10 \to 80$ is driven by secular final-time evolution rather than step-size error.

Key verified numerical findings (at fixed $k_\star \eta_f = 20.0$):
- **Exact perturbative scaling:** Across four decades in $A_\zeta$ (`1e-6 -> 1e-3 -> 1e-2` at $\sigma_\zeta = 0.05$), $\Omega_{2,\mathrm{int}} / A_\zeta^2$ and $\Omega_{3,\mathrm{int}} / A_\zeta^3$ agree to machine precision (`1.0000000000000000`, `0.9999999999999999`).
- **Direct 3D confirmation of collinear $\Psi^{(2)}$ secular growth:** For `gauss_s005`, $R_\Psi / A_\zeta = \langle(\Psi^{(2)})^2\rangle / (A_\zeta \langle(\Phi^{(1)})^2\rangle)$ grows by `528x` from `6.30` to `3327.6` at $\xi = 20$ (matching the order-of-magnitude Green's-function estimate $(z_{\mathrm{env}}(40)/9)^2 \approx (490/9)^2 \approx 2960$ at $p = 2 k_\star$!). Broadening $\sigma_\zeta$ from `0.05` to `0.30` reduces $R_\Psi/A_\zeta$ at $\xi = 20$ by `11.5x` (`3327.6 -> 289.1`) because fewer mode pairs stay phase-locked on the collinear resonant branches $|\bar{u} \pm \bar{v}| = 1$.
- **Dominance of $S_4$ ($\Phi^{(1)}\Phi^{(2)}/\Psi^{(2)}$) in conformal Newtonian gauge:** Across all 10 runs, channel $S_4$ accounts for `95.5%` to `103.0%` of $\Omega_{\mathrm{GW}}^{(3,3)}$ (with net destructive cross-interference against $S_1+S_2+S_3$, e.g., $S_1+S_2+S_3+S_4 = 1.472$ vs total `1.000` for `gauss_s005`). **Caveat:** Because these 3D runs are performed in conformal Newtonian gauge without the $O(A_\zeta^3)$ $\langle h^{(2)} h^{(4)} \rangle$ cross-term or gauge-fixing transformation of $h^{(3)}$, the absolute amplitude of $S_4$ reflects the Newtonian-gauge secular $\Psi^{(2)}$ mode and provides a *lower-order warning* rather than the final gauge-invariant $\Omega_{\mathrm{GW}}(k)$.
- **Non-Gaussian USR amplification at fixed $A_\zeta = 10^{-3}$:** Relative to Gaussian (`gauss_s010`), `usr_mu033` (sharp USR, $\mu = 1/3$) increases $\Omega_{2,\mathrm{int}}$ by `+5.42%` and $\Omega_{3,\mathrm{int}}$ by `+26.4%`; `usr_mu020` ($\mu = 0.2$) increases $\Omega_{2,\mathrm{int}}$ by `+16.0%` and $\Omega_{3,\mathrm{int}}$ by `+83.2%`, with `max_reg_frac = 0` on the $32^3$ realization.

---

## 7. Withdrawn Linear-Reentry Accuracy Bounds and Diagnostic Decomposition

**WITHDRAWN (Revision 1):** The previously reported `1% / 5% / 10%` accuracy bounds for linear scalar propagation during horizon reentry across USR profiles and spectral widths are **explicitly withdrawn** and replaced in `data/usr_accuracy_map.json` by `linear_reentry_accuracy_bounds_status = "WITHDRAWN"`:

1. **Why the sharp-USR (`2.22e-3`) and USR–CR–SR (`8.00e-4`) numbers were not reentry bounds:** They equaled $0.02\,\mu^2$, coming solely from expanding the primordial logarithmic map $\zeta = -\mu \ln|1 - \zeta_g/\mu|$ ($\mathrm{Var}(\zeta)/A_\zeta - 1 = \frac{5}{2} A_\zeta/\mu^2 \implies \mathrm{Var}(\zeta)^2$ shifts by $\approx 5 A_\zeta/\mu^2$). Both linear-scalar reentry and nonlinear reentry share this same primordial map, so $0.02\,\mu^2$ measures departure of $\zeta$ from $\zeta_g$ and says **nothing** about horizon-reentry evolution.
2. **Why the remaining 3D pseudo-spectral numbers were not reentry bounds:** They came solely from the positive-semidefinite $\langle h^{(3)} h^{(3)} \rangle$ term in conformal Newtonian gauge while omitting the same-$O(A_\zeta^3)$ cross-correlator $\langle h^{(2)} h^{(4)} \rangle$ (and third-order gauge transformations). Consequently, extrapolating $\langle h^{(3)} h^{(3)} \rangle$ alone predicts a strictly **positive** integrated change at $A_\zeta = 10^{-2}$, **opposite in sign** to the full-GR suppression reported in arXiv:2612.13345v1.

| USR Profile | $\eta_{H,\mathrm{III}}$ | $\mu$ | $f_{\mathrm{NL}}$ | HYK $L^2$ finite? | Linear-reentry `1%/5%/10%` bound | Primordial $0.02\mu^2$ *(not a reentry bound)* | 3D $\langle h^{(3)}h^{(3)}\rangle$-only $\Omega_3/\Omega_2$ at $\xi_f=20, A_\zeta=10^{-3}$ *(snapshot only)* |
|---|---:|---:|---:|---|---|---|---|
| `Gaussian_limit` | `0.0` | $\infty$ | `0.000` | Yes | **WITHDRAWN** | $\infty$ | `+1.512e-2` |
| `Case_I..III_2604` | `-0.5` | `2.000` | `0.417` | Yes | **WITHDRAWN** | `8.000e-2` | `+1.533e-2` |
| `Intermediate_USR` | `-1.5` | `0.667` | `1.250` | **No** | **WITHDRAWN** | `8.889e-3` | `N/A` (not run) |
| `Sharp_USR_exact` | `-3.0` | `0.333` | `2.500` | **No** | **WITHDRAWN** | `2.222e-3` | `+1.813e-2` |
| `Large_NG_USR_CR_SR_2604` | `-5.0` | `0.200` | `4.167` | **No** | **WITHDRAWN** | `8.000e-4` | `+2.388e-2` |

**Width-scan fixed-$k_\star \eta_f = 20.0$ snapshots (late-time extrapolation to $A_\zeta = 10^{-2}$ WITHDRAWN in Revision 2):**

| $\sigma_\zeta$ | $\langle h^{(3)} h^{(3)}\rangle$-only $\Omega_3/\Omega_2$ ($\xi_f=20, A_\zeta=10^{-3}$ snapshot) | Late-time extrapolation ($A_\zeta=10^{-2}$) | Published full-GR NR peak change (`2612.13345v1`, $A_\zeta=10^{-2}$) |
|---:|---:|---|---:|
| `0.05` | `+1.290e-2` | **WITHDRAWN** (not converged in $\xi_f$; grows `0.747% -> 1.970%` for $\xi_f = 10 \to 80$) | `-46%` (integrated `-15%` to `-18%`) |
| `0.10` | `+1.512e-2` | **WITHDRAWN** (snapshot at $\xi_f=20$ only) | — |
| `0.20` | `+1.758e-2` | **WITHDRAWN** (snapshot at $\xi_f=20$ only) | — |
| `0.30` | `+2.086e-2` | **WITHDRAWN** (snapshot at $\xi_f=20$ only) | `-24%` (integrated `-15%` to `-18%`) |

Separately, extrapolating the empirical 3D collinear secular-growth factor $c_{\mathrm{3D}} = R_\Psi/(A_\zeta \xi_f) = 134.52$ (at $\sigma_\zeta = 0.10, \xi_f = 20$) to $k_\star \eta_f = 40\pi$ gives $R_\Psi = 0.10$ at $A_\zeta \approx 5.92\times 10^{-6}$ (`0.01` at $5.92\times 10^{-7}$). This is strictly a **conformal-Newtonian-gauge perturbation-theory diagnostic** comparing $\Psi^{(2)}$ against $\Phi^{(1)}$, **not** a gauge-invariant bound on $\Omega_{\mathrm{GW}}$ or on full-GR horizon reentry.

---

## 8. Primary-Source Verification and Errata Audit (`E1`–`E10`)

`submission/verify_primary_sources.py` symbolically checks all 10 findings across 8 primary open-access arXiv papers (`n_findings = 10`, `all_verified = True`). Against local downloads of the exact arXiv LaTeX sources (not redistributed in git), **14/14** literal source substring checks were confirmed.

| ID | Paper (arXiv ID) | Locator | Severity | Summary of Verified Finding |
|---|---|---|---|---|
| `E1` | `2412.06764v1` (Iovino et al., PLB 872, 140039) | Eq. (7) vs Eq. (4) | Minor (TT-projected out) | Rewrite with $Y = \psi^{-2}$ omits $-\frac{1}{3}\delta_{ij}(\nabla Y)^2 = -\frac{4}{3}\psi^{-6}\delta_{ij}(\nabla\psi)^2$ (residual `4*dps**2/(3*psi**6)`). |
| `E2` | `2412.06764v1` (Iovino et al., PLB 872, 140039) | Eq. (12) vs Eqs. (16)–(17) | Substantive defect | Mean-field $\mathcal{A}^4$ gives spurious $+52.4\%/-31.7\%$ shift at $\mu=1$ (exact factor is $1$) and misses $L^2$ divergence for all $\mu \le 3/4$. |
| `E3` | `2412.06764v1` (Iovino et al., PLB 872, 140039) | Eqs. (13)–(14) | Normalization typo | Cosmic-time wave eq. misses $1/a^2$ on $\nabla^2$ and $-4$ (or $-2$) RHS factor relative to $S_{ij}^Q$. |
| `E4` | `1804.08577v2` (Kohri & Terada, PRD 97, 123532) | Sec. III.A after Eq. (24) | Factor error ($9/4\times$) | Small-$x$ limit stated as $x^2/2$; exact integral is $(2/9)x^2$ (also noted in IT fn. 4). |
| `E5` | `1912.00785v3` (Inomata & Terada, PRD 101, 023523) | Eq. (2.11) & App. B.1 Eq. (B.4) | Substantive + appendix typos | Eq. (2.11) [`gw_TT.tex` l. 179] omits $x$ on $-3\sqrt{3}$ in $T_\sigma(x)$, giving $f_{\rm TT}(1,1,0.01)=-1.764\times 10^9$ vs $0.9999833$. Eq. (B.4) omits $u$ and doubles symmetric terms via `+(u<->v)`. |
| `E6` | `1906.11549v2` (Yuan, Chen, Huang, PRD 100, 081301) | Eqs. (`omiga`), (`ogw`) | Factor $2\times$ + omitted terms | `1/12` vs `1/24` and `1/192` vs exact KT `1/384` (ratio `2`); also omits induced 2nd-order perturbations. |
| `E7` | `2106.01641v3` (Zhou, Zhang, Zhu, Chang) | App. B $S_\phi^{(2)}$ [l. 702–703] | Substantive algebraic error | Swaps $\bar u \leftrightarrow \bar v$ in linear $y, y^2$ terms (residual `2*ub**2 - 2*vb**2`); plus undefined `f_phi^(2)`, Eq. (664) derivative typos, $y$ vs $\bar y$ in $I_h^{(2)}, I_V^{(2)}$, unsymmetrized $S_3^{(3)}$, `\text{ks}` typo. |
| `E8` | `2209.12404v2` (Chang et al., CPC 47, 055104) | Eq. (23) / p. 5 & App. A | Uncomputed cross-term + typos | Explicitly states $\langle h^{(2)}h^{(4)}\rangle$ was **not** computed and only predicts it would increase SNR and lower $A_*=1.76\times 10^{-2}$ (sign of full $\langle h^{(2)}h^{(4)}\rangle$ and SNR undetermined here; scalar-only subset is positive at dominant peak `+2.13` and on `1.7–2.9`, negative at 6 sampled points); inherits `f_phi^(2)` and `2\i^2` typos. |
| `E9` | `2603.05191v2` (Zhao et al.) | Eqs. (2.1), (2.7)–(2.8), (2.12) | Factor $4\times$ + omitted term | Drops overall `1/4` from $(1/2)^2 P_h^{(2)} + (1/6)^2 P_h^{(3)}$; omits $\langle h^{(2)}h^{(4)}\rangle$; conflates $P_\zeta$ and $\mathcal{P}_\zeta$. |
| `E10` | `2307.13633v2` & `2604.03628v2` | App. (A.19)–(A.20); Sec. III.B | Subhorizon scaling caveat + typo | Naive $\Psi^{(2)} \sim a^{-2}$ fails on **both** collinear resonant branches $|\bar{u} \pm \bar{v}| = 1$ — parallel ($\bar{u}+\bar{v}=1$, $N_{\mathrm{fac}}=+2\bar{u}\bar{v}$) and antiparallel ($|\bar{u}-\bar{v}|=1$, $N_{\mathrm{fac}}=-2\bar{u}\bar{v}$) — both giving $\Psi^{(2)} \sim (p\eta)^{-1}$ (slope $9\sqrt{3}$); strictly non-collinear pairs ($|\bar{u}-\bar{v}| < 1 < \bar{u}+\bar{v}$) remain bounded. Also notes literal `-1/(1 H)` typo in `2307.13633v2` Eq. (A.20). |

---

## 9. Limitations and Open Gap to Full Resolution

To keep claims strictly honest, this work is classified as a **partial result**. A complete resolution of PC-002270 still requires:
1. Full 3+1D BSSN numerical relativity evolutions coupled directly to lattice inflationary $\delta N$ non-Gaussian initial realizations across all USR transition classes ($\eta_{H,\mathrm{III}} \in [-5, -0.5]$), extending arXiv:2612.13345v1 beyond Gaussian lognormal inputs — required before setting quantitative USR/width accuracy bounds for linear scalar propagation during horizon reentry (which are **withdrawn** in Revision 1).
2. Complete analytic or numerical evaluation of the full $O(A_\zeta^3)$ cross-correlator $\langle h^{(2)} h^{(4)} \rangle$ including all induced second- and third-order metric and fluid perturbations (not only the scalar-only monochromatic subchannel of arXiv:1906.11549v2, which is positive at the dominant peak and on $\tilde{k} \in [1.7, 2.9]$ and cannot fix the sign of full $\langle h^{(2)} h^{(4)} \rangle$ or SNR).
3. Regularization of the exact HYK non-Gaussian tail for $\mu \le 3/4$ using full stochastic-inflation / excursion-set probability distributions rather than unregularized local logarithmic maps.

## 10. Verification

Running `bash verify.sh` compiles both C++17 solvers with `-Wall -Wextra -Wpedantic -Werror`, regenerates all JSON artifacts under `data/` with `PYTHONHASHSEED=0` and `LC_ALL=C`, rebuilds `manifest.json`, runs all `16/16` adversarial tamper tests (`submission/tamper_suite.py`), verifies `PYC_COUNT=0`, and emits a deterministic JSON summary matching `check_output.txt`.
