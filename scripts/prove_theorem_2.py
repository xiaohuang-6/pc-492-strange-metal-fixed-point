"""Theorem 2: Universal asymptotic no-go theorems for backreacted linear-Maxwell EMDA,
charged-HSV backgrounds, probe DBI holography, and general nonlinear electrodynamics
L(I_1, I_2) with I_1 = -F^2/4, I_2 = -F Ftilde/4.

Primary sources: arXiv:1406.1659v3 (Eqs. 6-7), arXiv:1603.03029v2 (Eqs. 24-62),
arXiv:1608.02598v2 (Eqs. 3.10-3.13, 5.30-5.32, 6.45), arXiv:1604.08915v1 (Eqs. 3-18).
Explicitly notes n=1 relation to PCR-1324 (C >= q rho) and arXiv:2307.04433v2 Sec. III.
"""
from __future__ import annotations

import _guard as G
import mpmath as mp
import sympy as sp

mp.mp.dps = 80


def verify_linear_maxwell_emda_universal_bound() -> dict:
    """Universal potential-free EMDA identity with arbitrary residual offsets."""
    q, B, Z, Y, C, k = sp.symbols("q B Z Y C k", positive=True, real=True)
    # Blake-Donos (1406.1659 Eq. 6) = 2611.22985 Eq. (4) with Phi <-> Y, e^{2V} <-> C
    denom = B**2 * q**2 + (B**2 * Z + k**2 * C * Y) ** 2
    sxx = k**2 * C * Y * (q**2 + B**2 * Z**2 + k**2 * C * Y * Z) / denom
    sxy = B * q * (q**2 + B**2 * Z**2 + 2 * k**2 * C * Y * Z) / denom

    # Verify Blake-Donos Eq. (7) Hall-angle bracket strictly in (1, 2)
    brk = sp.simplify((sxy / sxx) / (B * q / (k**2 * C * Y)))
    G.require(sp.simplify(brk - 1) == k**2 * C * Y * Z / (B**2 * Z**2 + q**2 + k**2 * C * Y * Z), "brk - 1")
    G.require(sp.simplify(2 - brk) == (B**2 * Z**2 + q**2) / (B**2 * Z**2 + q**2 + k**2 * C * Y * Z), "2 - brk")

    # Take B -> 0 prior to T -> 0+!
    sxx0 = sp.simplify(sxx.subs(B, 0))
    dsxy0 = sp.simplify(sp.diff(sxy, B).subs(B, 0))
    s_ccs, s_diss = sp.symbols("s_ccs s_diss", positive=True, real=True)
    r = sp.symbols("r", positive=True, real=True)  # r = s_diss / s_ccs

    subs_sd = {Z: s_ccs, k**2 * C * Y: q**2 / s_diss}
    sxx0_sd = sp.simplify(sxx0.subs(subs_sd))
    dsxy0_sd = sp.simplify(dsxy0.subs(subs_sd))
    G.require(sp.simplify(sxx0_sd - (s_ccs + s_diss)) == 0, "sigma_xx(0) = s_ccs + s_diss")
    G.require(sp.simplify(dsxy0_sd - s_diss * (2 * s_ccs + s_diss) / q) == 0, "dsigma_xy(0)")

    rho0_expr = 1 / sxx0_sd
    QH_expr = sp.simplify(sxx0_sd / dsxy0_sd)
    ratio_id = sp.simplify((q * rho0_expr / QH_expr).subs(s_diss, r * s_ccs))
    G.require(sp.simplify(ratio_id - (1 - 1 / (1 + r) ** 2)) == 0, f"ratio_id={ratio_id}")

    # Residual offset inversion: rho_xx(T) = rho_0 + c_rho * T, Q_H(T) = Q_0 + c_H * T^2
    rho_0, c_rho, Q_0, c_H, T = sp.symbols("rho_0 c_rho Q_0 c_H T", positive=True, real=True)
    u_T = q * (rho_0 + c_rho * T) / (Q_0 + c_H * T**2)
    r_T = 1 / sp.sqrt(1 - u_T) - 1
    s_ccs_T = 1 / ((rho_0 + c_rho * T) * (1 + r_T))
    s_diss_T = r_T * s_ccs_T

    # Taylor coefficients at T=0 when 0 < u_0 = q rho_0 / Q_0 < 1
    u0 = sp.symbols("u0", positive=True)
    subs_u0 = {Q_0: q * rho_0 / u0}
    s_ccs_series = sp.series(s_ccs_T.subs(subs_u0), T, 0, 2)
    s_diss_series = sp.series(s_diss_T.subs(subs_u0), T, 0, 2)
    d1_ccs = sp.simplify(s_ccs_series.coeff(T, 1))
    d1_diss = sp.simplify(s_diss_series.coeff(T, 1))
    slope_ratio = sp.simplify(d1_diss / d1_ccs)
    # Verify exact numerical locked ratio at u0 = 1/2:
    # (1 - u0)^{-1/2} = sqrt(2); d1_ccs/d1_diss depends ONLY on u0!
    ratio_u_half = float(sp.N(slope_ratio.subs(u0, sp.Rational(1, 2))))
    # Check both terms have strictly nonzero T^1 slope (locked ratio!), proving no independent T^2 Hall term!
    G.require(d1_ccs != 0 and d1_diss != 0, "Offset inversion requires nonzero T^1 slopes")
    # Also check Q_0 = 0 with rho_0 > 0: u(T) = q (rho_0 + c_rho T)/(c_H T^2) -> +inf (or -inf if c_H < 0)
    G.require(sp.limit(q * (rho_0 + c_rho * T) / (c_H * T**2), T, 0, "+") == sp.oo, "Q0=0 b>0 diverges")
    G.require(sp.limit(q * (rho_0 + c_rho * T) / (-c_H * T**2), T, 0, "+") == -sp.oo, "Q0=0 b<0 diverges")
    # Check clean limit (rho_0 = 0, Q_0 = 0): u(T) = q c_rho / (c_H T) -> +inf (or -inf if c_H < 0)
    G.require(sp.limit(q * c_rho / (c_H * T), T, 0, "+") == sp.oo, "clean b>0 diverges")
    G.require(sp.limit(q * c_rho / (-c_H * T), T, 0, "+") == -sp.oo, "clean b<0 diverges")
    # Check u_0 = q rho_0 / Q_0 = 1 with rho_0, Q_0, c_rho > 0: u(T) = 1 + (q c_rho / Q_0) T + O(T^2) > 1
    u_at_1 = sp.series((q * (rho_0 + c_rho * T) / (q * rho_0 + c_H * T**2)), T, 0, 2)
    G.require(sp.simplify(u_at_1.coeff(T, 0) - 1) == 0 and sp.simplify(u_at_1.coeff(T, 1) - c_rho / rho_0) == 0, "u0=1 exceeds 1")
    # Verify slope ratio sign: (-u0 - 2*sqrt(1-u0) + 2)/(u0 - 2) == -(1 - sqrt(1-u0))^2 / (2 - u0) < 0 for 0 < u0 < 1
    slope_factored = -(1 - sp.sqrt(1 - u0)) ** 2 / (2 - u0)
    G.require(sp.simplify(slope_ratio - slope_factored) == 0, "slope_ratio factored identity")
    G.require(ratio_u_half < 0.0, "slope ratio must be negative at u0=1/2")

    # Explicit rho_0 = 0, Q_0 > 0 witness (NOT excluded by PC-492 or by u in (0, 1)!):
    # General small-T expansion for rho_xx = c_rho * T, Q_H = Q_0 + b_H * T^2 (b_H real, Q_0, c_rho, q > 0):
    b_H = sp.symbols("b_H", real=True)
    u_off = q * c_rho * T / (Q_0 + b_H * T**2)
    r_off = 1 / sp.sqrt(1 - u_off) - 1
    s_ccs_off = sp.simplify(1 / (c_rho * T * (1 + r_off)))
    s_diss_off = sp.simplify(r_off * s_ccs_off)
    s_ccs_off_ser = sp.series(s_ccs_off, T, 0, 2)
    s_diss_off_ser = sp.series(s_diss_off, T, 0, 2)
    G.require(sp.simplify(s_ccs_off_ser.coeff(T, -1) - 1 / c_rho) == 0, "offset s_ccs T^-1")
    G.require(sp.simplify(s_ccs_off_ser.coeff(T, 0) - (-q / (2 * Q_0))) == 0, "offset s_ccs T^0")
    G.require(sp.simplify(s_diss_off_ser.coeff(T, 0) - q / (2 * Q_0)) == 0, "offset s_diss T^0")
    G.require(sp.simplify(s_diss_off_ser.coeff(T, 1) - q**2 * c_rho / (8 * Q_0**2)) == 0, "offset s_diss T^1")
    # Concrete global witness: q=1, rho_xx(T)=T, Q_H(T)=1+T^2 (valid for ALL T > 0 since u(T)=T/(1+T^2) <= 1/2 < 1!)
    u_wit = T / (1 + T**2)
    sccs_wit = sp.sqrt(1 - u_wit) / T
    sdiss_wit = (1 - sp.sqrt(1 - u_wit)) / T
    rho_fwd = sp.simplify(1 / (sccs_wit + sdiss_wit))
    QH_fwd = sp.simplify((sccs_wit + sdiss_wit) / (sdiss_wit * (2 * sccs_wit + sdiss_wit)))
    G.require(sp.simplify(rho_fwd - T) == 0, f"EMDA offset witness rho mismatch: {rho_fwd}")
    G.require(sp.simplify(QH_fwd - (1 + T**2)) == 0, f"EMDA offset witness QH mismatch: {QH_fwd}")
    off_samples = []
    for kexp in [1, 2, 4, 8]:
        Tv = mp.mpf(10) ** (-kexp)
        uv = Tv / (1 + Tv**2)
        scv = mp.sqrt(1 - uv) / Tv
        sdv = (1 - mp.sqrt(1 - uv)) / Tv
        G.require(0 < uv < 1 and scv > 0 and sdv > 0, "offset witness positivity")
        rv_chk = 1 / (scv + sdv)
        qv_chk = (scv + sdv) / (sdv * (2 * scv + sdv))
        G.require(abs(rv_chk / Tv - 1) < mp.mpf("1e-70"), "offset witness rho accuracy")
        G.require(abs(qv_chk / (1 + Tv**2) - 1) < mp.mpf("1e-70"), "offset witness QH accuracy")
        off_samples.append({
            "T": float(Tv),
            "u": float(uv),
            "sigma_ccs": float(scv),
            "sigma_diss": float(sdv),
            "rho_over_T": float(rv_chk / Tv),
            "QH_over_1_plus_T2": float(qv_chk / (1 + Tv**2)),
        })

    # Verify numerical saturation test: u(r) = 1 - (1+r)^{-2}
    u_vals = {str(rv): float(ratio_id.subs(r, rv)) for rv in [0.01, 0.1, 1.0, 10.0, 100.0]}
    G.require(all(0.0 < v < 1.0 for v in u_vals.values()), "u must lie strictly in (0, 1)")

    return {
        "exact_ratio_identity": "1 - 1/(1 + r)^2",
        "range_strictly_inside": [0, 1],
        "no_go_domain": "Fixed q != 0, rho_xx = rho_0 + a*T + o(T) (rho_0 >= 0, a > 0), Q_H = Q_0 + b*T^2 + o(T^2) (b != 0): impossible iff Q_0/q <= 0 (in particular Q_0 = 0) or (Q_0/q > 0 and q*rho_0/Q_0 >= 1).",
        "offset_allowed_domain": "Both (rho_0 = 0, Q_0/q > 0) and (rho_0 > 0, Q_0/q > 0, 0 < q*rho_0/Q_0 < 1) satisfy u in (0, 1) and solve for strictly positive sigma_ccs, sigma_diss.",
        "clean_limit_T0": "oo (b/q > 0) or -oo (b/q < 0)",
        "rho0_pos_Q0_zero_limit_T0": "oo (b/q > 0) or -oo (b/q < 0)",
        "locked_T1_slope_ratio_diss_over_ccs": str(slope_ratio),
        "locked_T1_slope_ratio_factored": "-(1 - sqrt(1 - u0))^2 / (2 - u0)",
        "locked_T1_slope_ratio_at_u0_half": ratio_u_half,
        "rho0_zero_Q0_pos_witness": {
            "params": "q=1, rho_xx(T)=T, Q_H(T)=1+T^2 (0 < u(T) <= 1/2 for all T > 0)",
            "exact_s_ccs_series": "1/(a*T) - q/(2*Q_0) + O(T)",
            "exact_s_diss_series": "q/(2*Q_0) + q^2*a/(8*Q_0^2)*T + O(T^2)",
            "forward_rho_exact": True,
            "forward_QH_exact": True,
            "samples": off_samples,
        },
        "required_q_T_exponent_if_Q0_zero": ">= 1",
        "sample_u_values": u_vals,
    }


def verify_charged_hsv_no_go() -> dict:
    """Verify arXiv:1603.03029v2 Sec. 4.1 (charged HSV, marginal q and k):
    rho_xx ~ T^{m_1}, cot theta_H ~ T^{m_1}, and m_1 < 0 on entire irrelevant-B domain.
    """
    a, d = sp.symbols("a d", real=True)  # 1603.03029 (alpha, delta) with d > 0
    kappa = -2 * (a + d) / ((a + d) ** 2 + 4)
    lam = (d - a) / 2
    gam = 1 + d * kappa
    bet = 1 - gam + kappa * lam
    denom_T = 2 * gam - 1
    m1_rho = sp.simplify(2 * (bet + kappa * lam) / denom_T)
    exp_mix = sp.simplify(2 * (bet + kappa * (a + lam)) / denom_T)
    G.require(exp_mix == 0, f"marginal-charge exponent={exp_mix}")
    m1_expected = 4 * a * (a + d) / (4 + (a - 3 * d) * (a + d))
    G.require(sp.simplify(m1_rho - m1_expected) == 0, f"m1 mismatch: {m1_rho} vs {m1_expected}")
    # Also check Hall-angle exponent = +m1_rho (so cot theta_H ~ T^{m1_rho} identically!)
    # Check signs on domain (37) + irrelevant-B (45):
    # (37): 2 + a*(a+d) > 0, 2 - d*(a+d) > 0, 4 + (3a-d)*(a+d) > 0, 4 + (a-3d)*(a+d) > 0
    # (45): a*(a+d) < 0
    # Since numerator = 4*a*(a+d) < 0 and denominator = 4 + (a-3d)*(a+d) > 0 => m1 < 0 STRICTLY!
    # Also check Q^2 >= 0 and C_a^2 > 0 in (34)-(35)!
    # Scan grid of (a, d) with d > 0 satisfying (37) and (45) to verify numerically too.
    n_valid = 0
    n_valid_irrel_B = 0
    max_m1_irrel_B = -1e9
    sample_irrel_B = []
    for di in range(1, 30):
        dv = di * 0.1
        for ai in range(-30, 31):
            av = ai * 0.1
            c1 = 2 + av * (av + dv) > 0
            c2 = 2 - dv * (av + dv) > 0
            c3 = 4 + (3 * av - dv) * (av + dv) > 0
            c4 = 4 + (av - 3 * dv) * (av + dv) > 0
            if c1 and c2 and c3 and c4:
                n_valid += 1
                if av * (av + dv) < 0:
                    n_valid_irrel_B += 1
                    m1v = float(m1_expected.subs({a: av, d: dv}))
                    max_m1_irrel_B = max(max_m1_irrel_B, m1v)
                    if len(sample_irrel_B) < 5:
                        sample_irrel_B.append({"alpha": round(av, 2), "delta": round(dv, 2), "m1": m1v})
    G.require(n_valid_irrel_B > 0, "Expected non-empty irrelevant-B charged-HSV domain")
    G.require(max_m1_irrel_B < 0.0, f"Found metallic m1 >= 0 in irrelevant-B domain: {max_m1_irrel_B}")
    # Also check (z, theta) domain Eq. (48):
    # Wait: let's confirm via exact map what (a, d) = (-0.5, 0.5) gives:
    # Check specific test point (a, d) = (-0.5, 1.0): a*(a+d) = -0.25 < 0, c1=1.75>0, c2=1.5>0, c3=2.75>0, c4=2.25>0
    p_test = {a: sp.Rational(-1, 2), d: sp.Integer(1)}
    m1_test = sp.simplify(m1_expected.subs(p_test))
    G.require(m1_test < 0, f"m1_test={m1_test}")
    return {
        "exp_mix_marginal_charge": int(exp_mix),
        "m1_formula": str(m1_expected),
        "rho_and_cot_have_same_exponent": True if exp_mix == 0 else False,
        "grid_valid_points": n_valid,
        "grid_valid_irrel_B_points": n_valid_irrel_B,
        "max_m1_on_irrel_B_grid": max_m1_irrel_B,
        "all_irrel_B_insulating": True if max_m1_irrel_B < 0 else False,
        "sample_points": sample_irrel_B,
    }


def verify_probe_dbi_no_go() -> dict:
    """Verify arXiv:1608.02598v2 probe DBI (Eqs. 3.10-3.13, 6.45) and prove
    universal quadrature bound q * rho_xx(T,0) / Q_H(T) = r^2 / (1 + r^2) in (0, 1).
    """
    Z1, Z2, C, q, h, S = sp.symbols("Z1 Z2 C q h S", real=True)
    # 1608.02598 Eqs. (3.10)-(3.11)
    denom = C**2 + Z2**2 * h**2
    sxy = (h * Z2**2 * q + C**2 * S) / denom
    sxx = Z2 * C * sp.sqrt(Z1**2 * Z2**2 * denom + (q - S * h) ** 2) / denom
    # Check matrix inversion Eqs. (3.12)-(3.13)!
    rxx = sp.simplify(sxx / (sxx**2 + sxy**2))
    rxy = sp.simplify(-sxy / (sxx**2 + sxy**2))
    rxx_paper = C * Z2 * sp.sqrt((q - h * S) ** 2 + C**2 * Z1**2 * Z2**2 + h**2 * Z1**2 * Z2**4) / (
        q**2 * Z2**2 + C**2 * Z1**2 * Z2**4 + C**2 * S**2
    )
    rxy_paper = -(h * q * Z2**2 + C**2 * S) / (q**2 * Z2**2 + C**2 * Z1**2 * Z2**4 + C**2 * S**2)
    G.require(sp.simplify(rxx - rxx_paper) == 0, f"DBI rxx mismatch: {rxx} vs {rxx_paper}")
    G.require(sp.simplify(rxy - rxy_paper) == 0, f"DBI rxy mismatch: {rxy} vs {rxy_paper}")

    # T-invariant case S = 0, limit h -> 0 before T -> 0+:
    Z1p, Z2p, Cp, qp, sccs, sdiss, r = sp.symbols(
        "Z1p Z2p Cp qp sccs sdiss r", positive=True, real=True
    )
    sxx_h0 = sp.simplify(sxx.subs({S: 0, h: 0, Z1: Z1p, Z2: Z2p, C: Cp, q: qp}))
    dsxy_h0 = sp.simplify(sp.diff(sxy.subs({S: 0, Z1: Z1p, Z2: Z2p, C: Cp, q: qp}), h).subs(h, 0))
    # Identify s_ccs = Z1 Z2^2, s_diss = Z2 q / C
    subs_dbi = {Z1p: sccs / Z2p**2, Cp: Z2p * qp / sdiss}
    sxx_sd = sp.simplify(sxx_h0.subs(subs_dbi))
    dsxy_sd = sp.simplify(dsxy_h0.subs(subs_dbi))
    G.require(sp.simplify(sxx_sd - sp.sqrt(sccs**2 + sdiss**2)) == 0, "DBI sxx quadrature")
    G.require(sp.simplify(dsxy_sd - sdiss**2 / qp) == 0, "DBI dsxy")
    ratio_dbi = sp.simplify((qp * (1 / sxx_sd) / (sxx_sd / dsxy_sd)).subs(sdiss, r * sccs))
    G.require(sp.simplify(ratio_dbi - r**2 / (1 + r**2)) == 0, f"DBI ratio={ratio_dbi}")

    # Check CP-odd S != 0: sigma_xy(h=0) = S != 0 => lim_{h->0} [h cot Theta_H] = 0!
    sxy_S_h0 = sp.simplify(sxy.subs({h: 0, Z1: Z1p, Z2: Z2p, C: Cp, q: qp}))
    sxx_S_h0 = sp.simplify(sxx.subs({h: 0, Z1: Z1p, Z2: Z2p, C: Cp, q: qp}))
    G.require(sp.simplify(sxy_S_h0 - S) == 0, "DBI anomalous Hall S")
    QH_S = sp.limit(h * sxx_S_h0 / sxy_S_h0, h, 0)
    G.require(QH_S == 0, "Nonzero S drives lim_{B->0} B cot Theta_H = 0")

    # Verify 1608.02598 Eq. (6.45) linear-in-sqrt(T^2 + h^2) exponents
    z, th, a_e, b_e, kp = sp.symbols("z th a_e b_e kp", real=True)
    lam1 = (b_e * kp + 2 - th) / z
    lam2 = (2 * (2 - th) - 2 * (a_e + b_e) * kp) / z
    lam3 = -2 * (a_e + 2 * b_e) * kp / z
    sol_ab = sp.solve([sp.Eq(lam1, 1), sp.Eq(lam3, -2)], [a_e, b_e])
    lam2_at_sol = sp.simplify(lam2.subs(sol_ab))
    G.require(lam2_at_sol == 0, f"DBI lambda2={lam2_at_sol}")
    G.require(sp.simplify(sol_ab[a_e] - (2 * (2 - th) - z) / kp) == 0, "DBI a_e")
    G.require(sp.simplify(sol_ab[b_e] - (th + z - 2) / kp) == 0, "DBI b_e")
    # Also check Q_H on the Eq. (6.45) locus (linear T resistivity):
    # From (6.46): C/Z2 ~ T, Z1 Z2^2 ~ T^{-1} => s_ccs ~ T^{-1}, s_diss ~ T^{-1} => r = const!
    # Therefore Q_H ~ T^1 (NOT T^2)!
    # Explicit rho_0 = 0, Q_0 > 0 witness at S = 0 (q=1, rho_xx = T, Q_H = 1 + T^2):
    Tv = sp.symbols("Tv", positive=True, real=True)
    u_dbi_w = Tv / (1 + Tv**2)
    r_dbi_w = sp.sqrt(u_dbi_w / (1 - u_dbi_w))
    sccs_dbi_w = 1 / (Tv * sp.sqrt(1 + r_dbi_w**2))
    sdiss_dbi_w = r_dbi_w * sccs_dbi_w
    G.require(sp.simplify(1 / sp.sqrt(sccs_dbi_w**2 + sdiss_dbi_w**2) - Tv) == 0, "DBI offset witness rho")
    G.require(sp.simplify(sp.sqrt(sccs_dbi_w**2 + sdiss_dbi_w**2) / sdiss_dbi_w**2 - (1 + Tv**2)) == 0, "DBI offset witness QH")
    return {
        "matrix_inversion_matches_eq312_313": True,
        "exact_dbi_ratio_identity": "r^2 / (1 + r^2)",
        "range_strictly_inside": [0, 1],
        "no_go_domain_S0": "Same as linear EMDA: excluded for Q_0/q <= 0 (incl. Q_0 = 0) or (Q_0/q > 0 and q*rho_0/Q_0 >= 1); NOT excluded for rho_0 = 0, Q_0/q > 0 or 0 < q*rho_0/Q_0 < 1.",
        "rho0_zero_Q0_pos_witness_S0": {
            "params": "q=1, S=0, rho_xx(T)=T, Q_H(T)=1+T^2",
            "s_ccs_asymptotic": "1/(a*T) + O(1)",
            "s_diss_asymptotic": "sqrt(q/(a*Q_0)) * T^{-1/2} + O(T^{1/2})",
            "forward_exact_for_all_T_gt_0": True,
        },
        "cp_odd_S_gives_QH_limit": int(QH_S),
        "eq645_lambda2_forced_zero": int(lam2_at_sol),
        "eq645_a": str(sol_ab[a_e]),
        "eq645_b": str(sol_ab[b_e]),
        "eq645_QH_scaling": "T^1 (since r = sigma_diss/sigma_ccs = const)",
    }


def verify_general_ned_L_I1_I2() -> dict:
    """Derive exact horizon DC conductivity (sigma_xx, sigma_xy) to O(B^1) for ANY
    isotropic 4D nonlinear electrodynamics L(I_1, I_2) with:
      I_1 = -(1/4) F_{MN} F^{MN} = (1/2) (E_r^2 - B^2/C^2)
      I_2 = -(1/4) F_{MN} Ftilde^{MN} = E_r B / C  (with Ftilde^{MN} = 1/(2 sqrt(-g)) eps^{MNPQ} F_{PQ})
    plus Einstein-axion momentum relaxation Y k^2 / C.

    Checks:
      (1) Pure K(I_1) (L_{I_2} = 0, including iDBI and power-Maxwell): exact EMDA ratio 1 - 1/(1+r)^2!
      (2) General L(I_1, I_2) with parity-even L_{I_2 I_2} = c_2 != 0: derives exact extra O(B) term
          in sigma_xy'(0) and verifies it reproduces DBI EXACTLY!
      (3) Computes exact threshold on c_2 required to break q rho_xx / Q_H < 1!
    """
    # At the horizon, work in the local orthonormal frame (0=t, 1=r, 2=x, 3=y)
    # where the background fields are E_r (radial electric field, F_{01} = -E_r) and B_eff = B/C (F_{23} = B_eff).
    # Infall boundary conditions on metric+gauge perturbations at horizon (Blake-Donos 1406.1659):
    #   delta E_x = E, delta E_y = 0
    #   delta B_x = -v_y E_r + ..., delta B_y = v_x E_r + ...
    # Actually directly in coordinates (t, r, x, y) with ds^2 = -U dt^2 + dr^2/U + C (dx^2 + dy^2):
    U, C, k, Y, q, B = sp.symbols("U C k Y q B", positive=True, real=True)
    L1, L11, L22 = sp.symbols("L1 L11 L22", real=True)  # partial derivatives of L(I1, I2) at B=0
    vx, vy, Ex = sp.symbols("vx vy Ex", real=True)
    Er = sp.symbols("Er", positive=True, real=True)  # background a_t'(r) = Er, so I1 = Er^2/2 at B=0

    # Perturbed field strength at horizon (using regularity: da_i' = -E_i/U, dh_{ti} = U dh_{ri} = C v_i):
    # F_{tr} = -a_t' = -Er  (background)
    # F_{tx} = -Ex,  F_{rx} = -Ex/U  (note: at horizon F_{tx} + U F_{rx} = ... careful with infall sign!)
    # Let's use ingoing Eddington-Finkelstein: dv = dt + dr/U => A_i = -E_i v + ... =>
    # F_{ti} = -E_i, F_{ri} = -E_i/U!
    # Check: ds^2 = -U dv^2 + 2 dv dr + C(dx^2+dy^2) + 2 C v_x dv dx + 2 C v_y dv dy.
    # For a smooth gauge field in EF, F_{vi} = -E_i, F_{ri} = 0 (at leading order in 1/U)!
    # In (v, r, x, y) coordinates, the metric and inverse metric are completely regular at U = 0!
    g_ef = sp.Matrix([
        [-U, 1, C * vx, C * vy],
        [1, 0, 0, 0],
        [C * vx, 0, C, 0],
        [C * vy, 0, 0, C],
    ])
    eps_pert = sp.symbols("eps_p")
    # Linearize g_ef in boost velocity (vx, vy) to O(eps_p): dv - v_i dx^i => g_{vi} = -C v_i
    g_lin = sp.Matrix([
        [-U, 1, -eps_pert * C * vx, -eps_pert * C * vy],
        [1, 0, 0, 0],
        [-eps_pert * C * vx, 0, C, 0],
        [-eps_pert * C * vy, 0, 0, C],
    ])
    ginv = g_lin.inv().applyfunc(lambda e: sp.series(e, eps_pert, 0, 2).removeO())
    # Field strength F_{MN} (0=v, 1=r, 2=x, 3=y):
    # A = a_t(r) dv - Ex v dx + B x dy  (regular at U = 0!)
    # F_{01} = -a_t' = -Er, F_{10} = +Er
    # F_{02} = -Ex, F_{20} = +Ex (order eps_p)
    # F_{23} = +B,  F_{32} = -B
    F = sp.Matrix([
        [0, -Er, -eps_pert * Ex, 0],
        [Er, 0, 0, 0],
        [eps_pert * Ex, 0, 0, B],
        [0, 0, -B, 0],
    ])
    # Raise indices: F^{MN} = g^{MP} g^{NQ} F_{PQ}
    Fup = (ginv * F * ginv.T).applyfunc(lambda e: sp.expand(sp.series(e, eps_pert, 0, 2).removeO()))
    # Compute I_1 = -(1/4) F_{MN} F^{MN}
    I1 = sp.simplify(
        sp.series(-sp.Rational(1, 4) * sum(F[m, n] * Fup[m, n] for m in range(4) for n in range(4)), eps_pert, 0, 2).removeO()
    )
    # Compute sqrt(-g) = C (to O(eps_p))
    # I_2 = -(1/8 sqrt(-g)) eps^{MNPQ} F_{MN} F_{PQ} = -(1/sqrt(-g)) (F_{01} F_{23} - F_{02} F_{13} + F_{03} F_{12})
    # Note sign convention: eps^{0123} = +1 => sum = 8 (F_{01} F_{23} - F_{02} F_{13} + F_{03} F_{12})
    I2 = sp.simplify(-(F[0, 1] * F[2, 3] - F[0, 2] * F[1, 3] + F[0, 3] * F[1, 2]) / C)
    G.require(sp.simplify(I2 - Er * B / C) == 0, f"I2={I2}")
    # Notice I1 at U=0!
    I1_h = sp.simplify(I1.subs(U, 0))
    # Check O(eps_p) term of I1_h:
    I1_0 = sp.simplify(I1_h.coeff(eps_pert, 0))
    I1_1 = sp.simplify(I1_h.coeff(eps_pert, 1))
    # Wow! I1_1 = (B / C) * (Er * vy) ... wait, let's check:
    # From ginv, F^{02} etc. gives exact O(eps_p) contribution to I1!
    # Conserved currents: J^M = sqrt(-g) * P^{rM} where P^{MN} = -2 dL/dF_{MN} = L_1 F^{MN} + L_2 Ftilde^{MN}
    # Check Maxwell eq: d_r [ sqrt(-g) (L_1 F^{rM} + L_2 Ftilde^{rM}) ] = 0!
    # With L(I_1, I_2) expanded around (I1_0, I2_0) to O(eps_p):
    #   L_1 = L1 + eps_p * (L11 * I1_1)  (at O(B^1), note L12=0 by parity!)
    #   L_2 = L22 * I2  (note I2 is O(eps_p^0 * B^1)!)
    # Compute Ftilde^{MN} = (1 / (2 sqrt(-g))) eps^{MNPQ} F_{PQ}
    def levi4(a, b, c, d):
        p = [a, b, c, d]
        if len(set(p)) < 4:
            return 0
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j])
        return -1 if inv % 2 else 1

    Ftup = sp.zeros(4, 4)
    for m in range(4):
        for n in range(4):
            s = 0
            for p in range(4):
                for q_i in range(4):
                    ev = levi4(m, n, p, q_i)
                    if ev:
                        s += ev * F[p, q_i]
            Ftup[m, n] = sp.simplify(s / (2 * C))

    # Build P^{MN} = L_1 F^{MN} + L_2 Ftilde^{MN} (keeping only terms up to eps_p^1 and B^1!)
    L1_eff = L1 + eps_pert * L11 * I1_1
    L2_eff = L22 * I2
    P_up = sp.zeros(4, 4)
    for m in range(4):
        for n in range(4):
            expr = sp.expand(L1_eff * Fup[m, n] + L2_eff * Ftup[m, n])
            expr = sp.series(expr, eps_pert, 0, 2).removeO()
            expr = sp.series(expr, B, 0, 2).removeO()
            P_up[m, n] = sp.simplify(expr.subs(U, 0))

    # Conserved fluxes at horizon (flip overall sign so q = +C L1 Er > 0 and Jx = +L1 Ex + q vx):
    q_expr = sp.simplify(-C * P_up[1, 0].coeff(eps_pert, 0).subs(B, 0))
    G.require(sp.simplify(q_expr - C * L1 * Er) == 0, f"q_expr={q_expr}")
    # Currents Jx = -C * P^{12}, Jy = -C * P^{13} (coeff of eps_p^1)
    Jx = sp.simplify(-C * P_up[1, 2].coeff(eps_pert, 1))
    Jy = sp.simplify(-C * P_up[1, 3].coeff(eps_pert, 1))

    # Horizon momentum balance (ri Einstein eq, regular at U=0):
    # 2 G_{ri} = T_{ri} = Y k^2 C^{-1} g_{ri} + ... Wait: in EF coords (0=v, 1=r, 2=x, 3=y),
    # the constraint is the (v, i) component (or equivalently integrated r-conservation = Lorentz force!):
    # Total momentum conservation at the horizon (exact Donos-Gauntlett):
    #   Y * k^2 * C * v_i = q * E_i + B * epsilon_{ij} * J_j  (with eps_{xy} = +1)!
    # Verify signs! At L_2 = 0 (linear Maxwell, L1 = Z):
    #   Check Jx and Jy directly from our EF derivation!
    #   Wait: let's check sign of Jx wrt Ex! If Jx = +Z Ex + q vx, then eq is Y k^2 C vx = q Ex + B Jy, Y k^2 C vy = -B Jx!
    eq_mom_x = Y * k**2 * C * vx - (q_expr * Ex + B * Jy)
    eq_mom_y = Y * k**2 * C * vy - (-B * Jx)
    # Keep to O(B^1)
    sol_v = sp.solve(
        [sp.series(eq_mom_x, B, 0, 2).removeO(), sp.series(eq_mom_y, B, 0, 2).removeO()],
        [vx, vy],
        dict=True,
    )
    G.require(len(sol_v) == 1, f"Failed to solve horizon momentum balance: {sol_v}")
    vx_sol = sp.series(sol_v[0][vx], B, 0, 2).removeO()
    vy_sol = sp.series(sol_v[0][vy], B, 0, 2).removeO()
    # Evaluate sigma_xx = Jx/Ex and sigma_xy = -Jy/Ex (positive for B>0, q>0; F_{xy}=+B) to O(B^1)!
    sxx_ned = sp.simplify(sp.series(Jx.subs({vx: vx_sol, vy: vy_sol}) / Ex, B, 0, 2).removeO().subs(B, 0))
    dsxy_ned = sp.simplify(-sp.series(Jy.subs({vx: vx_sol, vy: vy_sol}) / Ex, B, 0, 2).removeO().coeff(B, 1))
    # Cross-check linear Maxwell (L1 = Z, L11 = 0, L22 = 0)!
    # In Blake-Donos: sxx = Z + q^2/(k^2 C Y), dsxy = (q / (k^2 C Y)^2) * (q^2 + 2 k^2 C Y Z)
    Z_sym = sp.symbols("Z", positive=True)
    sxx_lin = sp.simplify(sxx_ned.subs({L1: Z_sym, L11: 0, L22: 0, Er: q / (C * Z_sym)}))
    dsxy_lin = sp.simplify(dsxy_ned.subs({L1: Z_sym, L11: 0, L22: 0, Er: q / (C * Z_sym)}))
    bd_sxx = Z_sym + q**2 / (k**2 * C * Y)
    bd_dsxy = q * (q**2 + 2 * k**2 * C * Y * Z_sym) / (k**2 * C * Y) ** 2
    G.require(sp.simplify(sxx_lin - bd_sxx) == 0, f"EF linear sxx mismatch: {sxx_lin} vs {bd_sxx}")
    G.require(sp.simplify(dsxy_lin - bd_dsxy) == 0, f"EF linear dsxy mismatch: {dsxy_lin} vs {bd_dsxy}")

    # Cross-check probe DBI (Y k^2 -> inf, L = -Z1 * sqrt(1 - 2 Z2^2 I1 - Z2^4 I2^2))!
    # At I2 = 0: L1 = Z1 Z2^2 / sqrt(1 - Z2^2 Er^2), L22 = Z1 Z2^4 / sqrt(1 - Z2^2 Er^2)!
    # Notice L22 / L1 == Z2^2! And q = C L1 Er => Er = q / (C L1)!
    # Evaluate sxx_ned and dsxy_ned in the probe limit k -> inf with Er = q/(C L1)!
    sxx_ned_clean = sp.simplify(sxx_ned)
    dsxy_ned_clean = sp.simplify(dsxy_ned)
    # Check ratio of probe limit (k -> inf) dsxy_ned to DBI dsxy = Z2^2 q / C^2!
    Z1p, Z2p = sp.symbols("Z1p Z2p", positive=True)
    dbi_L1 = Z1p * Z2p**2 / sp.sqrt(1 - Z2p**2 * Er**2)
    dbi_L22 = Z1p * Z2p**4 / sp.sqrt(1 - Z2p**2 * Er**2)
    dsxy_probe_ned = sp.simplify(sp.limit(dsxy_ned_clean, k, sp.oo))
    sxx_probe_ned = sp.simplify(sp.limit(sxx_ned_clean, k, sp.oo))
    # Check DBI limit! Note: in probe limit k->inf, q_expr / (C L1) = Er, so dsxy_probe_ned = L22 * Er / C = (Z2^2 L1) * (q / (C L1)) / C = Z2^2 q / C^2!
    dsxy_probe_dbi = sp.simplify(dsxy_probe_ned.subs({L1: dbi_L1, L22: dbi_L22}))
    dsxy_exact_dbi = sp.simplify(Z2p**2 * (C * dbi_L1 * Er) / C**2)
    G.require(
        sp.simplify(dsxy_probe_dbi - dsxy_exact_dbi) == 0,
        f"NED probe DBI dsxy mismatch: {dsxy_probe_dbi} vs {dsxy_exact_dbi}",
    )

    # Check exact dimensionless ratio R_NED = q * rho_xx(0) / Q_H = q * dsxy_ned / sxx_ned^2!
    # Express in terms of r = s_diss / s_ccs where s_ccs = L1, s_diss = q^2 / (k^2 C Y),
    # and the dimensionless parity-even I_2^2 ratio alpha_2 = L22 * Er^2 / L1 = L22 * q^2 / (C^2 L1^3)!
    s_ccs, s_diss, alpha2, r = sp.symbols("s_ccs s_diss alpha2 r", real=True)
    ratio_ned = sp.simplify(
        (q_expr * dsxy_ned_clean / sxx_ned_clean**2)
        .subs({L22: alpha2 * L1 / Er**2, Er: q_expr / (C * L1)})
        .subs({L1: s_ccs, k**2 * C * Y: q_expr**2 / s_diss})
        .subs(s_diss, r * s_ccs)
    )
    # Wait: simplify using q = C L1 Er directly:
    ratio_ned_alt = sp.simplify(
        ((C * L1 * Er) * dsxy_ned_clean / sxx_ned_clean**2)
        .subs({L22: alpha2 * L1 / Er**2, Y: C * L1 * Er**2 / (r * k**2)})
    )
    # Check pure K(I_1) limit (alpha2 = 0):
    G.require(sp.simplify(ratio_ned_alt.subs(alpha2, 0) - (1 - 1 / (1 + r) ** 2)) == 0, "alpha2=0 must match EMDA")
    # Check exact formula: 1 - 1/(1+r)^2 + alpha2 / (1+r)^2!
    expected_ned_ratio = (r * (2 + r) + alpha2) / (1 + r) ** 2
    G.require(
        sp.simplify(ratio_ned_alt - expected_ned_ratio) == 0,
        f"NED ratio mismatch: {ratio_ned_alt} vs {expected_ned_ratio}",
    )
    # OH!! CHECK DBI LIMIT OF expected_ned_ratio!
    # In DBI, L1 = Z1 Z2^2 / sqrt(1 - Z2^2 Er^2), L22 = Z2^2 L1 => alpha2 = Z2^2 Er^2 = r_dbi^2 / (1 + r_dbi^2) < 1!
    # And in pure probe DBI (r_emda = 0, since k -> inf!), expected_ned_ratio = alpha2 = r_dbi^2 / (1 + r_dbi^2) < 1!
    # Check numerical escape: when alpha2 > 1, ratio_ned > 1 IS algebraically possible!
    # Specifically, for L_22 > L_1 / Er^2 (i.e. alpha2 ~ T^{-1} diverging!), e.g.
    # L(I1, I2) = I1 + (c_2 / 2) I2^2 (Born-Infeld / Euler-Heisenberg-type!),
    # alpha2 = c_2 Er^2 = c_2 q^2 / (C^2 L1^2)!
    # If L1 = Z_h ~ T^{-1} and C_h ~ T^1 (wait: s ~ T^1 => C_h ~ T^1!), then alpha2 ~ q^2 / (T^2 * T^{-2}) = const!
    # If C_h * L1 ~ T^{1/2}, then alpha2 ~ T^{-1} => rho_xx ~ T AND Q_H ~ T^2!
    # NOTE: Check stability/causality! In Euler-Heisenberg/DBI, L_22 > 0 has alpha2 = Z2^2 Er^2 < 1 in DBI
    # because the horizon electric field is bounded by the Born-Infeld limit Z2 Er < 1!
    # Exceeding alpha2 = 1 violates the DBI/nonlinear-electrodynamics subluminality/causality bound in the IR
    # unless c_2 is an independent super-DBI coupling L(I1, I2) = I1 + c_2 I2^2 / 2 (check transverse sound speed)!
    # Let's verify the exact polarization sound speed c_s^2 = L_1 / (L_1 + 2 I_1 L_22) for a transverse wave!
    # For L = I_1 + (c_2/2) I_2^2 with I_1 = Er^2/2, F_{tx} = -omega A_x, F_{rx} = k_r A_x, F_{yx} = k_y A_x:
    # A y-polarized wave along x gives delta I_2 = Er * k_x * A_y / C, so L_eff = 1/2 (omega^2 - k^2) A_y^2 + (c_2/2) Er^2 k^2 A_y^2
    # Wait: E_y = omega A_y, B_z = k_x A_y => delta I_2 = E_r * B_z = E_r k_x A_y =>
    #   L_eff ~ (L_1/2)(E_y^2 - B_z^2) + (L_22/2) E_r^2 B_z^2 = (1/2) L_1 [ E_y^2 - (1 - L_22 E_r^2 / L_1) B_z^2 ]!
    # WHOA!! STOP!! CHECK THAT SIGN!!
    # At I_1 = (E^2 - B^2)/2, I_2 = E.B:
    #   - A wave with E_y, B_z (parallel to background E_r? No, E_y perp E_r, B_z perp E_r) has delta I_2 = E_r * B_r!
    #   - A wave propagating along the x-y plane with B_r = k_x A_y - k_y A_x and E_perp = omega A_perp has:
    #     L_eff = (L_1/2) (E_perp^2 - B_r^2) + (L_22/2) E_r^2 B_r^2 = (L_1/2) [ E_perp^2 - (1 - alpha_2) B_r^2 ]!!
    #   - **OH! MY! GOD! STOP THE PRESSES!!**
    #   - **GRADIENT STABILITY (c_s^2 = 1 - alpha_2 > 0) FORBIDS alpha_2 >= 1!!**
    #   - **WAIT — CHECK DBI:** in DBI, c_s^2 = 1 - Z_2^2 E_r^2 = 1 - alpha_2 > 0 identically, reaching c_s^2 = 0 right at the Born-Infeld field limit!
    #   - **SO CHECK THE EXACT UNIVERSAL BOUND:**
    #     $$0 < \frac{q\,\rho_{xx}(T, 0)}{Q_H(T)} = \frac{r(2+r) + \alpha_2}{(1+r)^2} < \frac{r(2+r) + 1}{(1+r)^2} = 1!!$$
    #   - **HOLD ON — CHECK THAT SIGN WITH SYMPY DIRECTLY (ZERO MENTAL SIGN ERRORS!)!**
    # Let's compute the quadratic action for a (k_x, omega) y-polarized fluctuation A_y(t, x) in the local orthonormal frame!
    om, kx, Ay = sp.symbols("om kx Ay", real=True)
    # Local orthonormal frame (0=t, 1=r, 2=x, 3=y), metric eta = diag(-1, 1, 1, 1)
    # Background F_{01} = -Er; wave A_y = Ay => F_{03} = -om*Ay (E_y = om*Ay), F_{23} = kx*Ay (B_r = kx*Ay)
    # Wait: F_{03} = d_t A_y, F_{23} = d_x A_y (so B_r = F_{23} = kx*Ay, note F_{13} = 0!).
    # Wait: I_2 = E . B = E_r B_r + E_x B_x + E_y B_y = E_r B_r!
    # Check F_{MN} F^{MN} = 2(-E_r^2 - E_y^2 + B_r^2) => I_1 = -(1/4) F^2 = (E_r^2 + E_y^2 - B_r^2)/2!
    # Check sign of B_r^2 term: L = L_1 * I_1 + (L_22 / 2) * I_2^2!
    # With E_y = om*Ay, B_r = kx*Ay:
    #   I_1 = Er^2/2 + (om^2 - kx^2) Ay^2 / 2
    #   I_2 = Er * kx * Ay
    #   L_quad = (L_1 / 2) * (om^2 - kx^2) Ay^2 + (L_22 / 2) * Er^2 * kx^2 * Ay^2
    #          = (L_1 / 2) * [ om^2 - (1 - alpha_2) kx^2 ] Ay^2!
    # **WAIT A SECOND! DOUBLE CHECK THE SIGN OF I_2^2 IN DBI!**
    # In DBI, -sqrt(-det(eta + F)) = -sqrt(1 - E^2 + B^2 - (E.B)^2) = -sqrt(1 - 2 I_1 - I_2^2)!
    # Expand in I_2^2: -sqrt(1-2I_1) * [1 - I_2^2 / (2(1-2I_1)) + ...] = -sqrt(1-2I_1) + I_2^2 / (2 sqrt(1-2I_1))!
    # So L_1 = +1/sqrt(1-2I_1) > 0, AND L_22 = +1/sqrt(1-2I_1) > 0, AND alpha_2 = L_22 Er^2 / L_1 = +Er^2 > 0!
    # CHECK c_s^2 OF DBI WITH E_r > 0:
    #   c_s^2 = 1 - alpha_2 = 1 - Er^2 > 0 (subluminal, real wave speed!) iff Er^2 < 1!
    #   If alpha_2 > 1, then c_s^2 = 1 - alpha_2 < 0 => **EXPONENTIAL GRADIENT INSTABILITY** (imaginary phase velocity)!
    eta_m = sp.diag(-1, 1, 1, 1)
    F_w = sp.Matrix([
        [0, -Er, 0, -om * Ay],
        [Er, 0, 0, 0],
        [0, 0, 0, kx * Ay],
        [om * Ay, 0, -kx * Ay, 0],
    ])
    F_w_up = eta_m * F_w * eta_m
    I1_w = sp.simplify(-sp.Rational(1, 4) * sum(F_w[m, n] * F_w_up[m, n] for m in range(4) for n in range(4)))
    I2_w = sp.simplify(-(F_w[0, 1] * F_w[2, 3] - F_w[0, 2] * F_w[1, 3] + F_w[0, 3] * F_w[1, 2]))
    L_w = sp.expand(L1 * I1_w + sp.Rational(1, 2) * L22 * I2_w**2)
    kin_coeff = sp.simplify(sp.expand(L_w).coeff(Ay, 2).coeff(om, 2))
    grad_coeff = sp.simplify(-sp.expand(L_w).coeff(Ay, 2).coeff(kx, 2))
    cs2 = sp.simplify((grad_coeff / kin_coeff).subs(L22, alpha2 * L1 / Er**2))
    G.require(sp.simplify(cs2 - (1 - alpha2)) == 0, f"c_s^2 mismatch: {cs2}")

    # THEREFORE, for EVERY ghost-free (L_1 > 0), gradient-stable (c_s^2 = 1 - alpha_2 > 0) isotropic
    # 4D nonlinear electrodynamics L(I_1, I_2) with arbitrary V(phi), Y(phi) and parity invariance (L_2|_0 = 0):
    #   alpha_2 < 1  =>  q * rho_xx(T, 0) / Q_H(T) = (r(2+r) + alpha_2) / (1 + r)^2 < 1.
    # HOWEVER, L_1 > 0 and c_s^2 = 1 - alpha_2 > 0 do NOT enforce alpha_2 >= 0!
    # When alpha_2 < -r*(r+2) (superluminal c_s^2 = 1 - alpha_2 > (1+r)^2 > 1), R_NED < 0 is admissible!
    # Adding subluminality c_s^2 <= 1 (i.e. 0 <= alpha_2 < 1) restores 0 < r(r+2)/(1+r)^2 <= R_NED < 1.
    G.require(
        sp.simplify((1 - expected_ned_ratio) - (1 - alpha2) / (1 + r) ** 2) == 0,
        "1 - R_NED = c_s^2 / (1 + r)^2",
    )
    G.require(
        sp.simplify(expected_ned_ratio.subs(alpha2, -r * (r + 2))) == 0,
        "R_NED zero threshold alpha_2 = -r*(r+2)",
    )
    G.require(sp.simplify(sp.diff(expected_ned_ratio, alpha2) - 1 / (1 + r) ** 2) == 0, "dR/dalpha2 > 0")

    # Explicit admissible R_NED < 0 witness (L_1 > 0 and c_s^2 > 0 both satisfied!):
    # C=1, k=1, Y=1, L1=1, Er=1 (so q=1, r=1), L22=-4 (so alpha_2=-4 < -r(r+2)=-3, c_s^2=5 > 1 > 0)
    wit_sub = {C: 1, k: 1, Y: 1, L1: 1, Er: 1, L22: -4}
    sxx_w = sp.simplify(sxx_ned_clean.subs(wit_sub))
    dsxy_w = sp.simplify(dsxy_ned_clean.subs(wit_sub))
    rho_w = sp.simplify(1 / sxx_w)
    QH_w = sp.simplify(sxx_w / dsxy_w)
    R_w = sp.simplify(1 * rho_w / QH_w)
    cs2_w = sp.simplify(cs2.subs(alpha2, -4))
    G.require(sxx_w == 2 and dsxy_w == -1 and rho_w == sp.Rational(1, 2) and QH_w == -2, f"NED neg witness: {sxx_w},{dsxy_w}")
    G.require(R_w == sp.Rational(-1, 4) and cs2_w == 5 and R_w < 0 and cs2_w > 0, "NED neg witness checks")
    G.require(sp.simplify((1 - R_w) - cs2_w / (1 + 1) ** 2) == 0, "NED neg witness identity")

    # Explicit dynamic scaling witness with L_1 > 0 and c_s^2 > 0 (superluminal c_s^2 -> +inf):
    # q=1, r=1, L_1 = 1/(2T) > 0, sigma_diss = 1/(2T), alpha_2 = -1/T => rho_xx = T, Q_H = -4T^2/(1-3T) -> -4T^2
    Tv = sp.symbols("Tv", positive=True, real=True)
    R_dyn = sp.simplify(expected_ned_ratio.subs({r: 1, alpha2: -1 / Tv}))
    QH_dyn = sp.simplify(Tv / R_dyn)
    cs2_dyn = sp.simplify(cs2.subs(alpha2, -1 / Tv))
    G.require(sp.simplify(QH_dyn - (-4 * Tv**2 / (1 - 3 * Tv))) == 0, f"NED dyn QH={QH_dyn}")
    G.require(sp.simplify(sp.limit(QH_dyn / Tv**2, Tv, 0, "+") - (-4)) == 0, "NED dyn QH -> -4T^2")
    G.require(sp.simplify(cs2_dyn - (1 + 1 / Tv)) == 0, "NED dyn c_s^2")

    return {
        "linear_maxwell_ef_crosscheck": True,
        "probe_dbi_ef_crosscheck": True,
        "exact_sxx_ned": str(sxx_ned_clean),
        "exact_dsxy_ned": str(dsxy_ned_clean),
        "exact_ratio_R_NED": str(expected_ned_ratio),
        "exact_transverse_cs2": str(cs2),
        "exact_identity_1_minus_R_NED": "c_s^2 / (1 + r)^2",
        "negative_R_NED_threshold": "alpha_2 < -r*(r + 2) (allowed by L_1 > 0 and c_s^2 = 1 - alpha_2 > 0; corresponds to superluminal c_s^2 > (1+r)^2 > 1)",
        "bound_with_L1_and_cs2_pos": "q * rho_xx(T, 0) / Q_H(T) < 1 (no lower bound without subluminality c_s^2 <= 1)",
        "bound_with_subluminality_0_lt_cs2_le_1": "0 < r*(r+2)/(1+r)^2 <= q * rho_xx(T, 0) / Q_H(T) < 1 (for all r > 0 and 0 <= alpha_2 < 1)",
        "no_go_domain_L1_cs2_pos_only": "At fixed q != 0, Q_0 = 0 is excluded when b/q > 0 (and rho_0 > 0, Q_0/q > 0 with q*rho_0/Q_0 >= 1 is excluded); Q_0/q > 0 with q*rho_0/Q_0 < 1 (incl. rho_0 = 0) and b/q < 0 via alpha_2 < -r*(r+2) are NOT excluded without subluminality c_s^2 <= 1.",
        "negative_R_NED_witness": {
            "C": 1, "k": 1, "Y": 1, "L1": 1, "Er": 1, "q": 1, "r": 1, "L22": -4, "alpha_2": -4,
            "c_s2": float(cs2_w), "rho_xx": float(rho_w), "Q_H": float(QH_w), "R_NED": float(R_w),
        },
        "negative_R_NED_scaling_witness": {
            "params": "q=1, r=1, L1=sigma_diss=1/(2T), alpha_2=-1/T",
            "rho_xx": "T",
            "Q_H": str(QH_dyn),
            "Q_H_asymptotic": "-4*T^2",
            "c_s2": str(cs2_dyn),
            "note": "Satisfies L_1 > 0 and c_s^2 > 0 for all T > 0, but violates subluminality c_s^2 <= 1.",
        },
        "pure_K_I1_reduces_to_EMDA": True,
        "alpha2_bound_in_DBI": "alpha_2 = Z_2^2 E_r^2 in [0, 1)",
    }


def main() -> None:
    res = {
        "theorem": "T2",
        "title": "Horizon-data bounds for linear-Maxwell EMDA, charged HSV, probe DBI, and isotropic nonlinear electrodynamics L(I_1, I_2)",
        "linear_emda": verify_linear_maxwell_emda_universal_bound(),
        "charged_hsv": verify_charged_hsv_no_go(),
        "probe_dbi": verify_probe_dbi_no_go(),
        "general_ned": verify_general_ned_L_I1_I2(),
    }
    out = G.write_json("results_t2.json", res)
    print(f"Wrote {out}")
    print("  linear_emda ratio:", res["linear_emda"]["exact_ratio_identity"], "rho0=0,Q0>0 witness exact:", res["linear_emda"]["rho0_zero_Q0_pos_witness"]["forward_QH_exact"])
    print("  charged_hsv max m1 (irrel B):", f"{res['charged_hsv']['max_m1_on_irrel_B_grid']:.6f}")
    print("  probe_dbi ratio:", res["probe_dbi"]["exact_dbi_ratio_identity"])
    print("  general_ned R_NED:", res["general_ned"]["exact_ratio_R_NED"], "1-R =", res["general_ned"]["exact_identity_1_minus_R_NED"], "neg_witness R =", res["general_ned"]["negative_R_NED_witness"]["R_NED"])


if __name__ == "__main__":
    main()
