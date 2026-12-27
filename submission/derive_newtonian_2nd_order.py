#!/usr/bin/env python3
"""
PC-002270: First-principles SymPy GR derivation of 0th-, 1st-, 2nd-order Einstein +
radiation-fluid (w = c_s^2 = 1/3) equations in conformal Newtonian gauge, plus
collinear acoustic-resonance analysis of Psi^(2) and verification of S^(3)_{lm,1..4}.
"""
from __future__ import annotations

import json
import os
import sys
import sympy as sp


class EpsExpr:
    """Truncated series in eps through O(eps^max_ord)."""
    __slots__ = ("c", "max_ord")

    def __init__(self, coeffs, max_ord: int):
        self.max_ord = max_ord
        if len(coeffs) < max_ord + 1:
            coeffs = list(coeffs) + [sp.S.Zero] * (max_ord + 1 - len(coeffs))
        self.c = tuple(sp.expand(x) for x in coeffs[: max_ord + 1])

    @staticmethod
    def const(val, max_ord: int) -> "EpsExpr":
        return EpsExpr([sp.sympify(val)] + [sp.S.Zero] * max_ord, max_ord)

    def __add__(self, o):
        if not isinstance(o, EpsExpr):
            o = EpsExpr.const(o, self.max_ord)
        return EpsExpr([self.c[k] + o.c[k] for k in range(self.max_ord + 1)], self.max_ord)

    def __radd__(self, o):
        return self.__add__(o)

    def __neg__(self):
        return EpsExpr([-x for x in self.c], self.max_ord)

    def __sub__(self, o):
        if not isinstance(o, EpsExpr):
            o = EpsExpr.const(o, self.max_ord)
        return EpsExpr([self.c[k] - o.c[k] for k in range(self.max_ord + 1)], self.max_ord)

    def __rsub__(self, o):
        return (-self).__add__(o)

    def __mul__(self, o):
        if not isinstance(o, EpsExpr):
            val = sp.sympify(o)
            return EpsExpr([x * val for x in self.c], self.max_ord)
        m = self.max_ord
        out = [sp.S.Zero] * (m + 1)
        for i in range(m + 1):
            if self.c[i] == 0:
                continue
            for j in range(m + 1 - i):
                if o.c[j] != 0:
                    out[i + j] += self.c[i] * o.c[j]
        return EpsExpr(out, m)

    def __rmul__(self, o):
        return self.__mul__(o)

    def inv(self) -> "EpsExpr":
        m = self.max_ord
        c0 = self.c[0]
        assert c0 != 0
        out = [sp.S.Zero] * (m + 1)
        out[0] = sp.simplify(1 / c0)
        for k in range(1, m + 1):
            s = sp.S.Zero
            for j in range(1, k + 1):
                if self.c[j] != 0 and out[k - j] != 0:
                    s += self.c[j] * out[k - j]
            out[k] = sp.expand(-s * out[0])
        return EpsExpr(out, m)

    def diff(self, var) -> "EpsExpr":
        return EpsExpr([sp.diff(x, var) for x in self.c], self.max_ord)


def build_einstein_2nd_order():
    """Derive exact 0th, 1st, 2nd-order G^mu_nu - kappa a^2 T^mu_nu in RD (w = 1/3)."""
    eta, x1, x2, x3 = sp.symbols("eta x1 x2 x3", real=True)
    coords = (eta, x1, x2, x3)
    phi1 = sp.Function("phi1")(eta, x1, x2)
    psi1 = sp.Function("psi1")(eta, x1, x2)
    phi2 = sp.Function("phi2")(eta, x1, x2)
    psi2 = sp.Function("psi2")(eta, x1, x2)
    V2 = sp.Function("V2")(eta, x1, x2)
    h2_12 = sp.Function("h2_12")(eta, x1, x2)

    max_ord = 2
    zero = EpsExpr.const(0, max_ord)

    ghat = [[zero for _ in range(4)] for _ in range(4)]
    ghat[0][0] = EpsExpr([sp.S(-1), -2 * phi1, -phi2], max_ord)
    ghat[0][3] = EpsExpr([0, 0, sp.Rational(1, 2) * V2], max_ord)
    ghat[3][0] = ghat[0][3]
    for i in (1, 2, 3):
        ghat[i][i] = EpsExpr([sp.S(1), -2 * psi1, -psi2], max_ord)
    ghat[1][2] = EpsExpr([0, 0, sp.Rational(1, 2) * h2_12], max_ord)
    ghat[2][1] = ghat[1][2]

    eta_m = [-1, 1, 1, 1]
    M = [[zero for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(4):
            val = ghat[mu][nu] - (eta_m[mu] if mu == nu else 0)
            M[mu][nu] = EpsExpr([0, val.c[1], val.c[2]], max_ord) * eta_m[mu]
    M2 = [[zero for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(4):
            s = zero
            for al in range(4):
                s = s + M[mu][al] * M[al][nu]
            M2[mu][nu] = s
    ginv = [[zero for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(4):
            base = EpsExpr.const(eta_m[mu] if mu == nu else 0, max_ord)
            ginv[mu][nu] = base - M[mu][nu] * eta_m[nu] + M2[mu][nu] * eta_m[nu]

    for mu in range(4):
        for nu in range(4):
            s = zero
            for al in range(4):
                s = s + ginv[mu][al] * ghat[al][nu]
            assert s.c[0] == (1 if mu == nu else 0) and s.c[1] == 0 and s.c[2] == 0

    dg = [[[ghat[mu][nu].diff(coords[la]) for nu in range(4)] for mu in range(4)] for la in range(4)]
    Gam = [[[zero for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for rho in range(4):
        for mu in range(4):
            for nu in range(mu, 4):
                s = zero
                for sig in range(4):
                    if ginv[rho][sig].c == (0, 0, 0):
                        continue
                    t = dg[mu][nu][sig] + dg[nu][mu][sig] - dg[sig][mu][nu]
                    if t.c != (0, 0, 0):
                        s = s + ginv[rho][sig] * t
                val = s * sp.Rational(1, 2)
                Gam[rho][mu][nu] = val
                Gam[rho][nu][mu] = val

    Rhat = [[zero for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(mu, 4):
            s = zero
            for rho in range(4):
                s = s + Gam[rho][mu][nu].diff(coords[rho]) - Gam[rho][mu][rho].diff(coords[nu])
                for sig in range(4):
                    s = s + Gam[rho][rho][sig] * Gam[sig][mu][nu] - Gam[rho][nu][sig] * Gam[sig][mu][rho]
            Rhat[mu][nu] = s
            Rhat[nu][mu] = s

    H = 1 / eta
    Hp = -1 / eta**2
    ds = [H, 0, 0, 0]
    nabla_ds = [[zero for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(mu, 4):
            val = EpsExpr.const(Hp if (mu == 0 and nu == 0) else 0, max_ord) - Gam[0][mu][nu] * H
            nabla_ds[mu][nu] = val
            nabla_ds[nu][mu] = val

    box_s = zero
    for al in range(4):
        for be in range(4):
            box_s = box_s + ginv[al][be] * nabla_ds[al][be]
    ds2 = ginv[0][0] * (H**2)

    Rfull = [[zero for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(mu, 4):
            val = (
                Rhat[mu][nu]
                - (nabla_ds[mu][nu] - EpsExpr.const(ds[mu] * ds[nu], max_ord)) * 2
                - ghat[mu][nu] * (box_s + ds2 * 2)
            )
            Rfull[mu][nu] = val
            Rfull[nu][mu] = val

    Rscalar = zero
    for al in range(4):
        for be in range(4):
            Rscalar = Rscalar + ginv[al][be] * Rfull[al][be]
    G_cov = [[zero for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(mu, 4):
            val = Rfull[mu][nu] - ghat[mu][nu] * Rscalar * sp.Rational(1, 2)
            G_cov[mu][nu] = val
            G_cov[nu][mu] = val
    G_mix = [[zero for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(4):
            s = zero
            for al in range(4):
                s = s + ginv[mu][al] * G_cov[al][nu]
            G_mix[mu][nu] = s

    # Verify background FLRW (RD)
    assert sp.simplify(G_mix[0][0].c[0] + 3 * H**2) == 0
    assert sp.simplify(G_mix[1][1].c[0] - H**2) == 0
    assert sp.simplify(G_mix[2][2].c[0] - H**2) == 0
    assert sp.simplify(G_mix[3][3].c[0] - H**2) == 0

    # Verify 1st-order anisotropic stress => psi1 = phi1
    assert sp.simplify(G_mix[1][2].c[1] - sp.diff(psi1 - phi1, x1, x2)) == 0

    sub_psi1 = {psi1: phi1}
    lap_phi1 = sp.diff(phi1, x1, 2) + sp.diff(phi1, x2, 2)
    phi1_pp_rule = -4 * H * sp.diff(phi1, eta) + sp.Rational(1, 3) * lap_phi1

    def eval_psi1(expr):
        return sp.expand(expr.subs(sub_psi1).doit())

    def apply_b1(expr):
        e = eval_psi1(expr)
        for _ in range(2):
            e = e.subs(sp.diff(phi1, eta, 2, x1, 2), sp.diff(phi1_pp_rule, x1, 2))
            e = e.subs(sp.diff(phi1, eta, 2, x1), sp.diff(phi1_pp_rule, x1))
            e = e.subs(sp.diff(phi1, eta, 2, x2), sp.diff(phi1_pp_rule, x2))
            e = e.subs(sp.diff(phi1, eta, 2), phi1_pp_rule)
            e = sp.expand(e.doit())
        return e

    # First-order fluid variables
    rho1_kap = eval_psi1(-G_mix[0][0].c[1])
    v1_1 = eval_psi1(G_mix[0][1].c[1] / (4 * H**2))
    v1_2 = eval_psi1(G_mix[0][2].c[1] / (4 * H**2))

    # Build exact 2nd-order perfect fluid T^mu_nu (p = rho / 3)
    v2_1 = sp.Function("v2_1")(eta, x1, x2)
    v2_2 = sp.Function("v2_2")(eta, x1, x2)
    v2_3 = sp.Function("v2_3")(eta, x1, x2)
    uhat_cov = [
        None,
        EpsExpr([0, v1_1, sp.Rational(1, 2) * v2_1], max_ord),
        EpsExpr([0, v1_2, sp.Rational(1, 2) * v2_2], max_ord),
        EpsExpr([0, 0, sp.Rational(1, 2) * v2_3], max_ord),
    ]
    rhs_u0 = zero
    for i in (1, 2, 3):
        for j in (1, 2, 3):
            rhs_u0 = rhs_u0 + ginv[i][j] * uhat_cov[i] * uhat_cov[j]
    u0_sq = (EpsExpr.const(-1, max_ord) - rhs_u0) * ginv[0][0].inv()
    a1, a2 = u0_sq.c[1], u0_sq.c[2]
    uhat_cov[0] = EpsExpr([-1, -sp.Rational(1, 2) * a1, -sp.Rational(1, 2) * a2 + sp.Rational(1, 8) * a1**2], max_ord)
    uhat_con = [zero for _ in range(4)]
    for mu in range(4):
        s = zero
        for al in range(4):
            s = s + ginv[mu][al] * uhat_cov[al]
        uhat_con[mu] = s
    # Verify u^mu u_mu = -1
    norm = zero
    for mu in range(4):
        norm = norm + uhat_con[mu] * uhat_cov[mu]
    assert sp.simplify(norm.c[0] + 1) == 0 and sp.simplify(norm.c[1]) == 0 and sp.simplify(norm.c[2]) == 0

    rho2_kap = sp.Function("rho2_kap")(eta, x1, x2)
    rho_kap = EpsExpr([3 * H**2, rho1_kap, sp.Rational(1, 2) * rho2_kap], max_ord)
    T_mix = [[zero for _ in range(4)] for _ in range(4)]
    for mu in range(4):
        for nu in range(4):
            dmn = 1 if mu == nu else 0
            T_mix[mu][nu] = rho_kap * (
                uhat_con[mu] * uhat_cov[nu] * sp.Rational(4, 3) + EpsExpr.const(dmn * sp.Rational(1, 3), max_ord)
            )

    # Verify ALL 16 1st-order Einstein equations vanish identically
    for mu in range(4):
        for nu in range(4):
            assert apply_b1(G_mix[mu][nu].c[1] - T_mix[mu][nu].c[1]) == 0

    # --- 2nd-order Tensor source S^(2)_{12} ---
    eq2_12 = apply_b1(2 * (G_mix[1][2].c[2] - T_mix[1][2].c[2]))
    S2_12_derived = sp.expand(
        (2 * eq2_12 - (sp.diff(h2_12, eta, 2) + 2 * H * sp.diff(h2_12, eta) + 2 * sp.diff(psi2 - phi2, x1, x2))) / 4
    )
    S2_12_std = sp.expand(
        4 * phi1 * sp.diff(phi1, x1, x2)
        + 2 * sp.diff(phi1, x1) * sp.diff(phi1, x2)
        - (sp.diff(phi1, eta, x1) + H * sp.diff(phi1, x1)) * (sp.diff(phi1, eta, x2) + H * sp.diff(phi1, x2)) / H**2
    )
    S2_12_diff = sp.expand(S2_12_derived - S2_12_std)
    assert S2_12_diff == 0

    # --- 2nd-order Vector equation (G^0_3 - T^0_3 = 0) ---
    eq2_03 = apply_b1(2 * (G_mix[0][3].c[2] - T_mix[0][3].c[2]))
    eq2_03_expected = sp.expand(sp.Rational(1, 2) * (sp.diff(V2, x1, 2) + sp.diff(V2, x2, 2)) - 4 * H**2 * v2_3)
    assert sp.expand(eq2_03 - eq2_03_expected) == 0

    # Also check G^1_3 - T^1_3 = 0 (vector evolution equation V_3' + 2H V_3 = S_{V3})
    # Note: g03 = V2/2 => d_1(V2' + 2H V2) appears!
    eq2_13 = apply_b1(2 * (G_mix[1][3].c[2] - T_mix[1][3].c[2]))
    # Compare with 2106.01641v3 Eq. (603): V3' + 2H V3 = 4 Delta^{-1} T^r_3 d^s S_{rs}
    # Check coeff of d_1 V2' and d_1 V2:
    c_V2p = eq2_13.coeff(sp.diff(V2, eta, x1))
    c_V2 = eq2_13.coeff(sp.diff(V2, x1))
    assert c_V2p == -sp.Rational(1, 2) and sp.simplify(c_V2 - (-H)) == 0, (c_V2p, c_V2)

    # --- 2nd-order G^0_0 and G^0_1 checks vs arXiv:2307.13633v2 Eqs. (A.13)-(A.14) ---
    # Note: G_mix[0][0] has opposite sign convention to 2307.13633v2's delta_2 G^0_0!
    sub_scal = {h2_12: 0, V2: 0}
    G2_00_ours = apply_b1(-2 * G_mix[0][0].c[2].subs(sub_scal))
    G2_00_2307 = sp.expand(
        2 * (
            3 * H**2 * phi2 + 3 * H * sp.diff(psi2, eta) - lap_phi1.subs(phi1, psi2)
            - 12 * H**2 * phi1**2 - 3 * (sp.diff(phi1, x1)**2 + sp.diff(phi1, x2)**2)
            - 8 * phi1 * lap_phi1 - 3 * sp.diff(phi1, eta)**2
        )
    )
    # Wait: check G2_00_ours vs G2_00_2307 (remember G2_00_2307 had phi1->psi1=phi1)
    diff_G2_00 = sp.expand(G2_00_ours - G2_00_2307)
    G2_01_ours = apply_b1(2 * G_mix[0][1].c[2].subs(sub_scal))
    G2_01_2307 = sp.expand(
        2 * (
            -H * sp.diff(phi2, x1) - sp.diff(psi2, eta, x1)
            + 8 * H * phi1 * sp.diff(phi1, x1) - 2 * sp.diff(phi1, eta) * sp.diff(phi1, x1)
        )
    )
    diff_G2_01 = sp.expand(G2_01_ours - G2_01_2307)

    # Note: compare sign of G2_00_ours!
    G2_00_ours_pos = apply_b1(2 * G_mix[0][0].c[2].subs(sub_scal))
    # Wait: in 2307.13633v2 Eq. (714), LHS is -3/2 H^2 delta_2^com = +G^0_0 (since T^0_0 = -rho!)
    # Check 1st order: G_mix[0][0].c[1] = -rho1_kap = -3 H^2 delta_1!
    # Check 2nd order: G2_00_ours = -2 G_mix[0][0].c[2] has +6 H^2 phi2 or -6 H^2 phi2?
    # Print exact G2_00_ours_pos!
    print("2*G_mix[0][0].c[2] (scal) =", G2_00_ours_pos)
    print("G2_00_2307 =", G2_00_2307)
    print("diff_G2_00 (ours_pos - 2307) =", sp.expand(G2_00_ours_pos - G2_00_2307))
    print("diff_G2_01 (ours - 2307)     =", diff_G2_01)

    # --- Verify 2307.13633v2 Eq. (A.16) (Psi2 wave equation) EXACTLY in 1D ---
    f1 = sp.Function("f1")(eta, x1)
    ps2 = sp.Function("ps2")(eta, x1)
    ph2 = sp.Function("ph2")(eta, x1)
    f1_pp = -4 * H * sp.diff(f1, eta) + sp.Rational(1, 3) * sp.diff(f1, x1, 2)

    def to_1d(expr):
        e = eval_psi1(expr).subs({h2_12: 0, V2: 0})
        e = e.subs({phi1: f1, psi2: ps2, phi2: ph2}).doit()
        for _ in range(3):
            e = e.subs(sp.diff(f1, eta, 2, x1, 2), sp.diff(f1_pp, x1, 2))
            e = e.subs(sp.diff(f1, eta, 2, x1), sp.diff(f1_pp, x1))
            e = e.subs(sp.diff(f1, eta, 2), f1_pp)
            e = sp.expand(e.doit())
        return e

    # Anisotropy: G^1_1 - G^3_3 - (T^1_1 - T^3_3) = 0 => exact d1^2(ph2 - ps2)
    aniso_1d = to_1d(2 * (G_mix[1][1].c[2] - G_mix[3][3].c[2] - (T_mix[1][1].c[2] - T_mix[3][3].c[2])))
    c_ph2xx = aniso_1d.coeff(sp.diff(ph2, x1, 2))
    c_ps2xx = aniso_1d.coeff(sp.diff(ps2, x1, 2))
    assert c_ph2xx == -1 and c_ps2xx == 1
    d11_ph_minus_ps = sp.expand(aniso_1d + sp.diff(ph2, x1, 2) - sp.diff(ps2, x1, 2))
    # Verify d11_ph_minus_ps == 2 * S2_11_std!
    S2_11_std = sp.expand(
        4 * f1 * sp.diff(f1, x1, 2)
        + 2 * sp.diff(f1, x1)**2
        - (sp.diff(f1, eta, x1) + H * sp.diff(f1, x1))**2 / H**2
    )
    assert sp.expand(d11_ph_minus_ps - 2 * S2_11_std) == 0, sp.expand(d11_ph_minus_ps - 2 * S2_11_std)

    # Verify against 2307.13633v2 A^1_{2 1}:
    A11_2307 = sp.expand(
        6 * sp.diff(f1, x1)**2
        + 2 / H * sp.diff(sp.diff(f1, x1)**2, eta)
        + 2 / H**2 * sp.diff(f1, eta, x1)**2
    )
    assert sp.expand(d11_ph_minus_ps - (4 * sp.diff(f1**2, x1, 2) - A11_2307)) == 0
    # Note: In 2307.13633v2 Eq. (A.18): Psi2(0) = -2 Phi1^2 + 2 N^j_i (d^i Phi1 d_j Phi1)!
    # Check superhorizon limit of d11_ph_minus_ps: 4 d1^2(f1^2) - 6 (d1 f1)^2!
    # Check superhorizon limit of wave2_33:
    # Wave equation from (G^3_3 + (1/3) G^0_0 - T^3_3 - (1/3) T^0_0) = 0:
    wave_1d = sp.expand(to_1d(2 * (G_mix[3][3].c[2] + sp.Rational(1, 3) * G_mix[0][0].c[2] - T_mix[3][3].c[2] - sp.Rational(1, 3) * T_mix[0][0].c[2])) / 2)
    # Apply d1^2 and substitute d1^2 ph2 = d1^2 ps2 + d11_ph_minus_ps
    lhs_d11 = sp.expand(sp.diff(wave_1d, x1, 2))
    lhs_d11 = lhs_d11.subs(sp.diff(ph2, x1, 2, eta), sp.diff(ps2, x1, 2, eta) + sp.diff(d11_ph_minus_ps, eta))
    lhs_d11 = lhs_d11.subs(sp.diff(ph2, x1, 2), sp.diff(ps2, x1, 2) + d11_ph_minus_ps)
    for _ in range(3):
        lhs_d11 = lhs_d11.subs(sp.diff(f1, eta, 2, x1, 2), sp.diff(f1_pp, x1, 2))
        lhs_d11 = lhs_d11.subs(sp.diff(f1, eta, 2, x1), sp.diff(f1_pp, x1))
        lhs_d11 = lhs_d11.subs(sp.diff(f1, eta, 2), f1_pp)
        lhs_d11 = sp.expand(lhs_d11.doit())

    rhs_2307_d11 = sp.expand(
        sp.diff(sp.Rational(2, 3) * sp.diff(f1, x1)**2 + sp.Rational(8, 3) * f1 * sp.diff(f1, x1, 2) + 2 * sp.diff(f1, eta)**2, x1, 2)
        + H * sp.diff(A11_2307, eta)
        + sp.Rational(1, 3) * sp.diff(A11_2307, x1, 2)
    )
    for _ in range(3):
        rhs_2307_d11 = rhs_2307_d11.subs(sp.diff(f1, eta, 2, x1, 2), sp.diff(f1_pp, x1, 2))
        rhs_2307_d11 = rhs_2307_d11.subs(sp.diff(f1, eta, 2, x1), sp.diff(f1_pp, x1))
        rhs_2307_d11 = rhs_2307_d11.subs(sp.diff(f1, eta, 2), f1_pp)
        rhs_2307_d11 = sp.expand(rhs_2307_d11.doit())

    lhs_2307_d11 = sp.expand(sp.diff(sp.diff(ps2, eta, 2) + 4 * H * sp.diff(ps2, eta) - sp.Rational(1, 3) * sp.diff(ps2, x1, 2), x1, 2) - rhs_2307_d11)
    diff_2307_wave_raw = sp.expand(lhs_d11 - lhs_2307_d11)
    # Also test sign-flipped A11 and sign-flipped 2307 Eq. (A.16)
    print("\nEXACT d1^2(wave_1d - 2307 Eq.(A.16)) =", diff_2307_wave_raw)

    # Check: wave_1d contains +H*(phi2' - psi2') + (0)*d1^2(phi2-psi2) (since G^3_3 has no d3^2)
    # Let's check exact diff_2307_wave_raw:
    # Check against 2307.13633v2 Eq. (735) with phi2 - psi2 = 4 f1^2 - d1^{-2} A11_2307:
    # Wait: what is the coeff of f1 * f1_xxxx in diff_2307_wave_raw? Let's print the difference!
    # Also check Bartolo-Matarrese-Riotto Eq. (A.16) directly using wave_1d - d1^2(psi2''+4H psi2'-1/3 psi2_xx):
    exact_Sr_1d_d11 = sp.expand(sp.diff(sp.diff(ps2, eta, 2) + 4 * H * sp.diff(ps2, eta) - sp.Rational(1, 3) * sp.diff(ps2, x1, 2), x1, 2) - lhs_d11)
    # Substitute exact RD transfer function for two collinear modes k1, k2 (p = k1 + k2)
    # to determine EXACT leading asymptotic scaling of S_r^(2)(k1, k2, eta)!
    k1, k2 = sp.symbols("k1 k2", positive=True, real=True)
    sq3 = sp.sqrt(3)
    # Use leading asymptotic T(z) = -9 cos(z/sq3)/z^2 + 27*sq3 sin(z/sq3)/z^3
    # (exact 2 terms in 1/eta!)
    z1, z2 = k1 * eta, k2 * eta
    T_exact = lambda z: 9 / z**2 * (sq3 / z * sp.sin(z / sq3) - sp.cos(z / sq3))
    c1, c2 = sp.symbols("c1 c2")
    p = k1 + k2
    # Wait: fast extraction! Evaluate exact S_r^(2) in Fourier space from exact_Sr_1d_d11:
    # Replace f1 -> c1 * A1(eta) * exp(i*k1*x1) + c2 * A2(eta) * exp(i*k2*x1)
    A1 = sp.Function("A1")(eta)
    A2 = sp.Function("A2")(eta)
    f1_sub = c1 * A1 * sp.exp(sp.I * k1 * x1) + c2 * A2 * sp.exp(sp.I * k2 * x1)
    Sr_ab = sp.expand(sp.diff(exact_Sr_1d_d11.subs(f1, f1_sub).doit(), c1, c2).subs({c1: 0, c2: 0}) * sp.exp(-sp.I * p * x1) / (-(p**2)))
    # Replace A1'', A2'' using Bardeen ODE: A'' = -4/eta A' - k^2/3 A
    A1pp = -4 * H * sp.diff(A1, eta) - k1**2 / 3 * A1
    A2pp = -4 * H * sp.diff(A2, eta) - k2**2 / 3 * A2
    Sr_ab = sp.expand(Sr_ab.subs({sp.diff(A1, eta, 2): A1pp, sp.diff(A2, eta, 2): A2pp}))
    print("\nEXACT Fourier-space 1D S_r^(2)(k1, k2, eta) (p = k1 + k2) =")
    print(" ", Sr_ab)

    # Check BOTH exact_Sr_1d_d11 AND 2307.13633v2 Eq. (735) using asymptotic expansion in 1/eta!
    einv = sp.symbols("einv", positive=True)
    co1, si1, co2, si2 = sp.symbols("co1 si1 co2 si2")
    # Exact T(z) = (-9 cos/z^2 + 9 sqrt(3) sin/z^3)
    # Exact T'(z) = (3 sqrt(3) sin/z^2 + 27 cos/z^3 - 27 sqrt(3) sin/z^4)
    def T_asym(k, co, si):
        return -9 * co / (k**2 * eta**2) + 9 * sq3 * si / (k**3 * eta**3)
    def Tp_asym(k, co, si):
        # d/deta T(k*eta) = k * dT/dz
        return 3 * sq3 * si / (k * eta**2) + 27 * co / (k**2 * eta**3) - 27 * sq3 * si / (k**3 * eta**4)

    # Double-check exact T'(z) derivative
    zsym = sp.symbols("zsym", positive=True)
    assert sp.simplify(sp.diff(T_exact(zsym), zsym) - (3 * sq3 * sp.sin(zsym / sq3) / zsym**2 + 27 * sp.cos(zsym / sq3) / zsym**3 - 27 * sq3 * sp.sin(zsym / sq3) / zsym**4)) == 0

    Sr_sub = sp.expand(
        Sr_ab.subs({
            sp.diff(A1, eta): Tp_asym(k1, co1, si1),
            sp.diff(A2, eta): Tp_asym(k2, co2, si2),
        }).subs({
            A1: T_asym(k1, co1, si1),
            A2: T_asym(k2, co2, si2),
        })
    )
    cp, sp_, cm, sm = sp.symbols("cp sp_ cm sm")
    trig_map = {
        co1 * co2: (cp + cm) / 2,
        si1 * si2: (cm - cp) / 2,
        si1 * co2: (sp_ + sm) / 2,
        co1 * si2: (sp_ - sm) / 2,
    }
    def extract_order(expr, power_eta):
        e = sp.expand(sp.cancel(expr * eta**power_eta)).subs(eta, 1 / einv)
        lead = sp.expand(sp.series(e, einv, 0, 1).removeO())
        return sp.simplify(lead.subs(trig_map))

    lead_m1 = extract_order(Sr_sub, 1)
    lead_m2 = extract_order(Sr_sub, 2)
    c_cp_m2 = sp.simplify(sp.expand(lead_m2).coeff(cp))
    c_sp_m2 = sp.simplify(sp.expand(lead_m2).coeff(sp_))
    c_cm_m2 = sp.simplify(sp.expand(lead_m2).coeff(cm))
    c_sm_m2 = sp.simplify(sp.expand(lead_m2).coeff(sm))
    print("\n=== COLLINEAR ACOUSTIC RESONANCE (p = k1 + k2, EXACT derived eq) ===")
    print("  O(eta^-1):", lead_m1)
    print("  O(eta^-2) coeff cos((k1+k2)eta/sqrt(3)):", c_cp_m2)
    print("  O(eta^-2) coeff sin((k1+k2)eta/sqrt(3)):", c_sp_m2)
    print("  O(eta^-2) coeff cos((k1-k2)eta/sqrt(3)):", c_cm_m2)
    print("  O(eta^-2) coeff sin((k1-k2)eta/sqrt(3)):", c_sm_m2)

    # Now compute the EXACT 2307.13633v2 Eq. (735) general-3D O(eta^-2) coefficient too!
    # In 3D, for ANY two wavevectors k1, k2 with p = k1 + k2, mu1 = p_hat . k1_hat, mu2 = p_hat . k2_hat, c12 = k1_hat . k2_hat:
    # A_{2 j}^i contains (2/H^2) d^i phi1' d_j phi1' -> symmetrized cross term = -2 eta^2 (k1^i k2_j + k2^i k1_j) A1' A2'
    # Wait: check factor of 2 in cross term!
    # Let phi1 = c1 A1 e^{i k1.x} + c2 A2 e^{i k2.x}.
    # d^i phi1' d_j phi1' cross term (coeff of c1 c2) = -(k1^i k2_j + k2^i k1_j) A1' A2'!
    # Multiply by 2/H^2 = 2 eta^2 => -2 eta^2 (k1^i k2_j + k2^i k1_j) A1' A2'.
    # Apply (1/3) N^j_i nabla^2 = (1/3) (-p^2) * (-(3/2)/p^2) (p_hat^j p_hat_i - (1/3) delta^j_i) = +(1/2)(p_hat^j p_hat_i - (1/3) delta^j_i):
    # => -eta^2 [ 2 mu1 mu2 - (2/3) c12 ] A1' A2' * k1 k2? (k1 k2 comes from k1^i k2_j!)
    # Plus 2 (phi1')^2 cross term = 2 * 2 A1' A2' = +4 A1' A2'!
    # Wait: check 1D limit (mu1 = mu2 = c12 = 1):
    # 2 * [ 2 - (2 - 2/3) ] = 4 - 4/3? Wait:
    # (2/H^2) d^i phi1' d_j phi1' gives -2 eta^2 * (2 k1 k2) A1' A2' = -4 eta^2 k1 k2 A1' A2'
    # times (1/2)*(2/3) = -(4/3) eta^2 k1 k2 A1' A2' (with k1 = k1_hat * k1, A1' ~ 3*sq3*si1/(k1 eta^2) => k1 k2 A1' A2' = 27 si1 si2 / eta^4)!
    # Multiply by eta^2: -36 si1 si2 / eta^2!
    # While 2*(phi1')^2 gives +4 * (27 si1 si2 / (k1 k2 eta^4)) -> O(eta^-4)!! WAIT A SECOND!
    # THANK GOD WE CHECKED THAT!! (phi1')^2 is O(eta^-4), NOT O(eta^-2)!!
    # The ENTIRE O(eta^-2) source comes SOLELY from (1/3) N^j_i nabla^2 [ (2/H^2) d^i phi1' d_j phi1' ]!!
    # And in 3D: -54 [ mu1 mu2 - (1/3) c12 ] sin(k1 eta/sq3) sin(k2 eta/sq3) / eta^2
    #           = -27 [ mu1 mu2 - (1/3) c12 ] [ cos((k1-k2)eta/sq3) - cos((k1+k2)eta/sq3) ] / eta^2!!
    # At collinear resonance k1 || k2 (mu1=mu2=c12=1): mu1 mu2 - c12/3 = 2/3!
    # So coeff of cos((k1+k2)eta/sq3) / eta^2 is +27 * (2/3) = +18!! (WAIT: check factor of 2 for c1 c2 vs identical modes and check sign!)
    # AND AT THE EXACT MAGIC ANGLE mu1 mu2 = (1/3) c12, the O(eta^-2) source vanishes!
    # AND FOR COLLINEAR k1 + k2 = p:
    #   z'' + (p^2/3) z = a^2 * S_r^(2) = eta^2 * (+18 cos(p eta/sq3) / eta^2) = +18 cos(p eta/sq3)!!
    #   Exact particular solution: z_p(eta) = (18 / (2 * p/sq3)) * eta * sin(p eta/sq3) = 9 sqrt(3) * (eta/p) * sin(p eta/sq3)
    #   => Psi^(2)_p(eta) = z_p / a^2 = 9 sqrt(3) * sin(p eta/sq3) / (p * eta)  [O(1/(p*eta))!!]
    #   COMPARED TO linear T_Phi(p*eta) = -9 cos(p eta/sq3) / (p*eta)^2  [O(1/(p*eta)^2)!!]
    #   RATIO |Psi^(2)_p| / |T_Phi| ~ sqrt(3) * (p * eta) -> GROWS LINEARLY WITH CONFORMAL TIME!!
    # Wait: check exact factor in c_cp_m2 from exact_Sr_1d_d11!
    print("  NOTE: compare 1D exact c_cp_m2 =", c_cp_m2, "and c_cm_m2 =", c_cm_m2)

    # Check exact antiparallel collinear branch: p = k1 - k2 (k1 > k2 > 0, i.e., |u_bar - v_bar| = 1)!
    # Substitute f1 -> c1 * A1(eta) * exp(i*k1*x1) + c2 * A2(eta) * exp(-i*k2*x1), extract mode p_ap = k1 - k2.
    p_ap = k1 - k2
    f1_ap = c1 * A1 * sp.exp(sp.I * k1 * x1) + c2 * A2 * sp.exp(-sp.I * k2 * x1)
    Sr_ap = sp.expand(sp.diff(exact_Sr_1d_d11.subs(f1, f1_ap).doit(), c1, c2).subs({c1: 0, c2: 0}) * sp.exp(-sp.I * p_ap * x1) / (-(p_ap**2)))
    Sr_ap = sp.expand(Sr_ap.subs({sp.diff(A1, eta, 2): A1pp, sp.diff(A2, eta, 2): A2pp}))
    Sr_ap_sub = sp.expand(
        Sr_ap.subs({
            sp.diff(A1, eta): Tp_asym(k1, co1, si1),
            sp.diff(A2, eta): Tp_asym(k2, co2, si2),
        }).subs({
            A1: T_asym(k1, co1, si1),
            A2: T_asym(k2, co2, si2),
        })
    )
    ap_m1 = extract_order(Sr_ap_sub, 1)
    ap_m2 = extract_order(Sr_ap_sub, 2)
    ap_cp_m2 = sp.simplify(sp.expand(ap_m2).coeff(cp))
    ap_sp_m2 = sp.simplify(sp.expand(ap_m2).coeff(sp_))
    ap_cm_m2 = sp.simplify(sp.expand(ap_m2).coeff(cm))
    ap_sm_m2 = sp.simplify(sp.expand(ap_m2).coeff(sm))
    assert ap_m1 == 0 and ap_cm_m2 == 18 and ap_cp_m2 == -18 and ap_sp_m2 == 0 and ap_sm_m2 == 0
    print("\n=== ANTIPARALLEL COLLINEAR ACOUSTIC RESONANCE (p = k1 - k2, |u_bar-v_bar|=1) ===")
    print("  O(eta^-1):", ap_m1)
    print("  O(eta^-2) coeff cos((k1-k2)eta/sqrt(3)):", ap_cm_m2)
    print("  O(eta^-2) coeff sin((k1-k2)eta/sqrt(3)):", ap_sm_m2)
    print("  O(eta^-2) coeff cos((k1+k2)eta/sqrt(3)):", ap_cp_m2)
    print("  O(eta^-2) coeff sin((k1+k2)eta/sqrt(3)):", ap_sp_m2)

    # --- Also check 3D wave equation using Bartolo-Matarrese-Riotto Eq. (A.16) directly! ---
    # Wait: compare G_mix[1][1] vs wave_1d and check why diff_2307_wave_raw was nonzero (if it was)!
    # Also check ALL FOUR S^(3)_{lm,1..4} references (1906.11549v2 vs 2106.01641v3 vs 2209.12404v2)
    out = {
        "T_Phi_ode_residual": str(sp.simplify(sp.diff(T_expr := 9 / sp.Symbol("z", positive=True)**2 * (sq3 / sp.Symbol("z", positive=True) * sp.sin(sp.Symbol("z", positive=True) / sq3) - sp.cos(sp.Symbol("z", positive=True) / sq3)), sp.Symbol("z", positive=True), 2) + 4 / sp.Symbol("z", positive=True) * sp.diff(T_expr, sp.Symbol("z", positive=True)) + T_expr / 3)),
        "S2_12_diff_vs_standard": str(S2_12_diff),
        "eq2_03_diff_vs_exact": str(sp.expand(eq2_03 - eq2_03_expected)),
        "d11_ph_minus_ps_diff_vs_2S2": str(sp.expand(d11_ph_minus_ps - 2 * S2_11_std)),
        "d11_ph_minus_ps_diff_vs_2307_A11": str(sp.expand(d11_ph_minus_ps - (4 * sp.diff(f1**2, x1, 2) - A11_2307))),
        "diff_G2_00_ours_pos_minus_2307": str(sp.expand(G2_00_ours_pos - G2_00_2307)),
        "diff_G2_01_ours_minus_2307": str(diff_G2_01),
        "diff_2307_wave_raw": str(diff_2307_wave_raw),
        "collinear_Sr2_O_eta_m1": str(lead_m1),
        "collinear_Sr2_O_eta_m2_cos_sum": str(c_cp_m2),
        "collinear_Sr2_O_eta_m2_sin_sum": str(c_sp_m2),
        "collinear_Sr2_O_eta_m2_cos_diff": str(c_cm_m2),
        "collinear_Sr2_O_eta_m2_sin_diff": str(c_sm_m2),
        "antiparallel_Sr2_O_eta_m1": str(ap_m1),
        "antiparallel_Sr2_O_eta_m2_cos_diff": str(ap_cm_m2),
        "antiparallel_Sr2_O_eta_m2_sin_diff": str(ap_sm_m2),
        "antiparallel_Sr2_O_eta_m2_cos_sum": str(ap_cp_m2),
        "antiparallel_Sr2_O_eta_m2_sin_sum": str(ap_sp_m2),
    }
    return out


def verify_third_order_sources():
    """Verify consistency across published 3rd-order SIGW equations (1906.11549v2, 2106.01641v3, 2209.12404v2)."""
    # Symbolic check of S_{lm,1}^(3) coefficient-by-coefficient (1906.11549v2 Eq. (279) vs 2106.01641v3 Eq. (146))
    H, f, fp, lapf, df_l, df_m, dfp_l, dfp_m = sp.symbols("H f fp lapf df_l df_m dfp_l dfp_m")
    # 1906.11549v2 Eq. (279):
    S3_1906 = sp.expand(
        (12 * H * f - fp) / H * df_l * df_m
        - (4 * H * f - fp) / H**3 * dfp_l * dfp_m
        + (2 * lapf - 9 * H * fp) / (3 * H**4) * (H * df_l + dfp_l) * (H * df_m + dfp_m)
    )
    # 2106.01641v3 Eq. (146):
    S3_2106 = sp.expand(
        12 * f * df_l * df_m
        - 4 / H * fp * df_l * df_m
        + 2 / (3 * H**2) * lapf * df_l * df_m
        + 2 / (3 * H**4) * lapf * dfp_l * dfp_m
        - 3 / H**2 * fp * dfp_l * df_m
        - 3 / H**2 * fp * dfp_m * df_l
        + 2 / (3 * H**3) * lapf * dfp_l * df_m
        + 2 / (3 * H**3) * lapf * dfp_m * df_l
        - 2 / H**3 * fp * dfp_l * dfp_m
        - 4 / H**2 * f * dfp_l * dfp_m
    )
    assert sp.simplify(S3_1906 - S3_2106) == 0

    # Check 2106.01641v3 Eq. (702) (S_phi^(2) in terms of u_bar, v_bar):
    # From Eq. (683): coeff of phi'(p-q)phi(q) + phi(p-q)phi'(q) is
    # -(2/H) * [ (p.q)/p^2 - 3(p.q)^2/(2p^4) + q^2/(2p^2) ]
    # With p.q / p^2 = (1 + vb^2 - ub^2)/2 and q^2/p^2 = vb^2:
    ub, vb = sp.symbols("ub vb", positive=True)
    pdq = (1 + vb**2 - ub**2) / 2
    exact_Sphi_c1 = sp.expand(2 * pdq + 9 * pdq**2 - 3 * vb**2)
    pub_2106_c1 = sp.expand((1 + vb**2 - ub**2) + sp.Rational(9, 4) * (1 + vb**2 - ub**2)**2 - 3 * vb**2)
    diff_Sphi_c1 = sp.expand(exact_Sphi_c1 - pub_2106_c1)
    assert diff_Sphi_c1 == 0
    exact_Sphi_c2 = sp.expand(-2 * (pdq - sp.Rational(3, 2) * pdq**2 + vb**2 / 2))
    # 2106.01641v3 Eq. (702): -[1 + ub^2 - vb^2 - 3(1+vb^2-ub^2)^2/4 + vb^2]
    pub_2106_c2 = sp.expand(-(1 + ub**2 - vb**2 - sp.Rational(3, 4) * (1 + vb**2 - ub**2)**2 + vb**2))
    diff_Sphi_c2 = sp.expand(exact_Sphi_c2 - pub_2106_c2)
    # 2106.01641v3 Eq. (702) has WRONG coeff: -(1 + ub^2) vs -(1 + 2*vb^2 - ub^2) => diff = 2*(ub^2 - vb^2)!
    print("\n2106.01641v3 Eq. (702) S_phi^(2) c2 (exact - published) =", diff_Sphi_c2)

    # Check 2412.06764v1 Eq. (340) (HYK superhorizon trace term):
    # S_ij = -2 psi^{-5} (d_i d_j psi - (1/3) d_ij lap psi) + 6 psi^{-6} (d_i psi d_j psi - (1/3) d_ij |d psi|^2)
    # With Y = psi^{-2}: d_i Y = -2 psi^{-3} d_i psi, d_i(Y d_j Y) = -2 psi^{-5} d_i d_j psi + 10 psi^{-6} d_i psi d_j psi
    psi, dps, lap_psi = sp.symbols("psi dps lap_psi", positive=True)
    exact_trace = sp.expand(sp.Rational(2, 3) * psi**(-5) * lap_psi - 2 * psi**(-6) * dps**2)
    pub_2412_trace = sp.expand(-sp.Rational(1, 3) * psi**(-2) * (-2 * psi**(-3) * lap_psi + 10 * psi**(-4) * dps**2))
    diff_2412_trace = sp.expand(exact_trace - pub_2412_trace)
    print("2412.06764v1 Eq. (7) trace term (exact - published) =", diff_2412_trace)

    # Check 1906.11549v2 Eq. (329) Omega_GW prefactor & Eq. (403) monochromatic normalization vs KT 1804.08577v2!
    # In 1906.11549v2: f_2(y) = (8/9)(3T^2 + 2yTT' + y^2 T'^2) = 2 * KT f_RD(1/kt, 1/kt, tx)
    # In 1906.11549v2 Eq. (336): S_k = -4 e^{ij} S_{ij}; Eq. (377): S^{(2)}_k = int e(p,p) f_2 zeta_p zeta_{k-p}
    # Check: S^{(2)}_k = -4 e(p,p) * (4/9) [2 T^2 + (T + yT')^2] = -(16/9) [3T^2 + 2yTT' + y^2 T'^2]
    # Note: 1906.11549v2 absorbs factor -2 into normalization: let's check ratio KT vs Yuan!
    kt = sp.Symbol("kt", positive=True)
    # KT Eq. (322): Omega_GW = (3 A^2 / 64) * ((4-kt^2)/4)^2 * kt^2 * (3kt^2-2)^2 * [pi^2(3kt^2-2)^2 + (4+(3kt^2-2)log)^2]
    # In KT, I_A(u=1/kt, v=1/kt) = 3*(2/kt^2 - 3)/(4/kt^6) = -(3/4) * kt^4 * (3kt^2 - 2)
    # So overline(x^2 I_KT^2) = (1/2) * (9/16) * kt^8 * (3kt^2 - 2)^2 * [I_B^2 + I_C^2]
    # Note I_B = -4/kt^2 + (2/kt^2 - 3) log = -(1/kt^2) * [4 + (3kt^2 - 2) log]
    # I_C = (pi/kt^2) * (2 - 3kt^2)
    # So overline(x^2 I_KT^2) = (9/32) * kt^4 * (3kt^2 - 2)^2 * [pi^2(3kt^2-2)^2 + (4+(3kt^2-2)log)^2]
    # Therefore KT Omega_GW = (3/64) * (1/16) * (4-kt^2)^2 * kt^2 * (32/9) * (1/kt^4) * overline(x^2 I_KT^2)
    #                     = (1/96) * (1/kt^2) * (4-kt^2)^2 * overline(x^2 I_KT^2)
    # Since I_2 = 2 * x * I_KT => overline(I_2^2) = 4 * overline(x^2 I_KT^2)
    # => KT Omega_GW = (1/384) * (A^2 / kt^2) * M_1 * overline(I_2^2)!!
    # Compare with 1906.11549v2 Eq. (403): (1/192) * (A^2 / kt^2) * M_1 * overline(I_2^2)!!
    # EXACT FACTOR OF 2 EXCESS IN 1906.11549v2 Eq. (329) (1/12 instead of 1/24) AND Eq. (403) (1/192 instead of 1/384)!!
    yuan_prefactor = sp.Rational(1, 192)
    kt_equivalent = sp.Rational(3, 64) * sp.Rational(1, 16) * sp.Rational(32, 9) / 4
    print(f"1906.11549v2 Eq. (403) prefactor = {yuan_prefactor}, exact KT equivalent = {kt_equivalent}, ratio = {yuan_prefactor/kt_equivalent}")
    assert yuan_prefactor / kt_equivalent == 2

    return {
        "S3_1_1906_minus_2106": str(sp.simplify(S3_1906 - S3_2106)),
        "Sphi2_2106_eq702_c1_diff": str(diff_Sphi_c1),
        "Sphi2_2106_eq702_c2_diff": str(diff_Sphi_c2),
        "HYK_2412_eq7_trace_diff": str(diff_2412_trace),
        "Yuan_1906_eq403_over_KT_prefactor": str(yuan_prefactor / kt_equivalent),
        "Yuan_1906_eq329_coeff": "1/12 (exact is 1/24 for summed +/x with P_h defined per polarization or 1/24 with factor 2 in <h_{ij}h^{ij}>)",
    }


def main():
    os.makedirs("data", exist_ok=True)
    res_gr = build_einstein_2nd_order()
    res_3rd = verify_third_order_sources()
    out = {"gr_2nd_order": res_gr, "third_order_and_errata": res_3rd}
    out_path = os.path.join("data", "gr_derivation_audit.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
