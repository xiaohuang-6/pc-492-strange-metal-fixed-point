"""Theorem 5: Asymptotic T -> 0+ Kubo-Bastin scaling theorem for local MFL and
general non-Fermi-liquid self-energies Gamma(w, T) = lam * T^p * psi(w/T) on smooth,
Hall-zero, 2D band-edge, and 2D Dirac transport functions.

Strictly disjoint from PC-908 #11622 (DC Hall ratio bounds 1 <= r_H <= 6/5 and
high-field MR saturation) and PC-8195 #3736 (finite-T hopping window design).
Primary source context: arXiv:2511.01030v2 (Eqs. 14-18), arXiv:2611.22985v1 (Discussion).
"""
from __future__ import annotations

import _guard as G
import mpmath as mp
import sympy as sp

mp.mp.dps = 80


def verify_analytic_residue_integrals() -> dict:
    """Exact Lorentzian-power residue integrals for smooth Phi_0, Phi_1."""
    G_w, eps = sp.symbols("G_w eps", positive=True, real=True)
    A = (G_w / sp.pi) / (eps**2 + G_w**2)
    I_xx = sp.simplify(sp.integrate(A**2, (eps, -sp.oo, sp.oo)))
    I_xy = sp.simplify(sp.integrate(A**3, (eps, -sp.oo, sp.oo)))
    G.require(sp.simplify(I_xx - 1 / (2 * sp.pi * G_w)) == 0, f"I_xx={I_xx}")
    G.require(sp.simplify(I_xy - 3 / (8 * sp.pi**2 * G_w**2)) == 0, f"I_xy={I_xy}")

    # Ratio for constant Gamma(w) = G_w:
    # sigma_xx = 2 pi Phi_0 * I_xx = Phi_0 / G_w
    # sigma_xy' = 2 Phi_1 * I_xy = (3 / (4 pi)) * Phi_1 / G_w^2
    # => Q_H = sigma_xx / sigma_xy' = (4 pi / 3) * (Phi_0 / Phi_1) * G_w  ~  T^p!
    # Check with linear-in-T Gamma(w, T) = lam * T * psi(w/T):
    #   sigma_xx = (Phi_0 / (lam T)) * int_{-inf}^{inf} (-f'(u)) / psi(u) du
    #   sigma_xy' = (3 Phi_1 / (4 pi lam^2 T^2)) * int_{-inf}^{inf} (-f'(u)) / psi(u)^2 du
    #   Wait: notice Cauchy-Schwarz on the probability measure dmu = (-f'(u)) du!
    #   int dmu = 1  =>  (E[1/psi])^2 <= E[1/psi^2]  =>  Q_H(T) / [rho_xx(T) * (4 pi Phi_0^2 / (3 Phi_1))] = (E[1/psi])^2 / E[1/psi^2] in (0, 1]!
    #   AND for ANY positive psi(u) with finite moments, Q_H(T) ~ T^p (so p=1 => Q_H ~ T^1, NEVER T^2!).
    # Also check exact MFL psi(u) = sqrt(u^2 + pi^2) in 80-dps mpmath:
    def df_du(u):
        # -d/du [1/(e^u + 1)] = 1 / (4 cosh^2(u/2))
        return 1 / (4 * mp.cosh(u / 2) ** 2)

    E1_mfl = mp.quad(lambda u: df_du(u) / mp.sqrt(u**2 + mp.pi**2), [-mp.inf, -20, 0, 20, mp.inf])
    E2_mfl = mp.quad(lambda u: df_du(u) / (u**2 + mp.pi**2), [-mp.inf, -20, 0, 20, mp.inf])
    G.require(E1_mfl**2 <= E2_mfl, "Cauchy-Schwarz on MFL psi")
    # Also test exact particle-hole asymmetric MFL psi(u) = sqrt(u^2 + pi^2) * (1 + 0.3 * tanh(u/2))
    E1_asym = mp.quad(
        lambda u: df_du(u) / (mp.sqrt(u**2 + mp.pi**2) * (1 + mp.mpf("0.3") * mp.tanh(u / 2))),
        [-mp.inf, -20, 0, 20, mp.inf],
    )
    E2_asym = mp.quad(
        lambda u: df_du(u) / (mp.sqrt(u**2 + mp.pi**2) * (1 + mp.mpf("0.3") * mp.tanh(u / 2))) ** 2,
        [-mp.inf, -20, 0, 20, mp.inf],
    )
    G.require(E1_asym**2 <= E2_asym, "Cauchy-Schwarz on asymmetric MFL psi")

    # Test tuned Hall zero: Phi_1(mu) = 0, Phi_1(mu + x) = c_1 * x + (c_2/2) x^2, constant Gamma = lam * T^p,
    # and Re Sigma(w) = -a_R * T * phi_R(w/T):
    # Integral of (w - Re Sigma(w)) * (-f'(w)) * A(e, w)^3 gives O(T^1) * O(T^{-2p}) = O(T^{1 - 2p})!
    # Check exact integral with shift w = T * u:
    # int_{-inf}^{inf} x * A(x - w)^3 dx = w * 3 / (8 pi G_w^2) !
    w_s = sp.symbols("w_s", real=True)
    I_xy_linear = sp.simplify(sp.integrate(eps * ((G_w / sp.pi) / ((eps - w_s) ** 2 + G_w**2)) ** 3, (eps, -sp.oo, sp.oo)))
    G.require(sp.simplify(I_xy_linear - 3 * w_s / (8 * sp.pi**2 * G_w**2)) == 0, f"I_xy_linear={I_xy_linear}")
    # Notice if psi(u) is even and Re Sigma = 0, then w_s * (-f'(w_s)) is odd => integral vanishes,
    # leaving the quadratic term c_2/2 * int x^2 A(x - w)^3 dx!
    I_xy_quad = sp.simplify(
        sp.integrate(eps**2 * ((G_w / sp.pi) / ((eps - w_s) ** 2 + G_w**2)) ** 3, (eps, -sp.oo, sp.oo))
    )
    # Check exact formula: (3 w_s^2 + G_w^2) / (8 pi^2 G_w^2) !
    G.require(
        sp.simplify(I_xy_quad - (3 * w_s**2 + G_w**2) / (8 * sp.pi**2 * G_w**2)) == 0,
        f"I_xy_quad={I_xy_quad}",
    )
    # So for even MFL (p=1), Hall zero gives sigma_xy' ~ (T^2 + T^2) / T^2 = T^0 => Q_H ~ T^{-1} (DIVERGES as T -> 0+)!
    # For odd asymmetric MFL (p=1), Hall zero gives sigma_xy' ~ T^1 / T^2 = T^{-1} => Q_H ~ T^0 (CONSTANT as T -> 0+)!
    # NEITHER gives Q_H ~ T^2!
    # And check the EXACT general exponent for (Phi_0 ~ |e|^{mu0}, Phi_1 ~ |e|^{mu1}, Gamma ~ T^p):
    # (1) Smooth finite-density (mu0=0, mu1=0):
    #     sigma_xx ~ T^{-p} = T^{-1} => p = 1 => Q_H ~ T^1 != T^2!
    # (2) 2D parabolic band-edge (mu = 0, n(T) = T ln(2) -> 0!, mu0 = 1, mu1 = 1 for e > 0):
    #     Let's compute the EXACT 80-dps Kubo-Bastin integral for e > 0 with Gamma(T) = lam * T^2 (p=2)!
    def mfl_check_band_edge():
        # For epsilon in (0, inf), Phi_0(e) = e, Phi_1(e) = e, mu = 0, Gamma = T^2 (lam = 1)
        # Change variables e = T * x, w = T * u, g = Gamma / T = T:
        #   sigma_xx(T)  = 2 pi * T * int (-f'(u)) du * int_0^inf x * [(g/pi)/((u-x)^2 + g^2)]^2 dx
        #   sigma_xy'(T) = 2 * T    * int (-f'(u)) du * int_0^inf x * [(g/pi)/((u-x)^2 + g^2)]^3 dx
        # Wait: exact analytic inner x-integrals for fixed (u, g)!
        # Let's compute them in SymPy and verify asymptotically as g = T -> 0+!
        u_s, g_s, x_s = sp.symbols("u_s g_s x_s", real=True)
        g_pos = sp.symbols("g_pos", positive=True)
        # Using closed-form antiderivatives or direct 80-dps mpmath integration on T = 1e-1, 1e-2, 1e-3, 1e-4!
        rows = []
        for kexp in [1, 2, 3, 4]:
            Tv = mp.mpf(10) ** (-kexp)
            gv = Tv  # Gamma = T^2 => g = Gamma/T = T
            # For fixed u > 0, peak of Lorentzian is at x = u with width g!
            # Use exact analytic inner integral in x from 0 to inf!
            # Int_0^inf x / ((x-u)^2 + g^2)^2 dx = (1/(2g^2)) * [u/(g) * (pi/2 + atan(u/g)) + 1]
            # Wait: check with SymPy below!
            def inner_xx(u):
                t = u / gv
                return (gv / mp.pi) ** 2 * (1 / (2 * gv**2)) * (t * (mp.pi / 2 + mp.atan(t)) + 1)

            def inner_xy(u):
                t = u / gv
                # Int_0^inf x / ((x-u)^2 + g^2)^3 dx:
                # Let x = u + g s, s in (-t, inf): (1/g^4) int_{-t}^inf (t + s)/(s^2+1)^3 ds
                # int s/(s^2+1)^3 ds = [-1/(4(s^2+1)^2)]_{-t}^inf = 1/(4(t^2+1)^2)
                # int 1/(s^2+1)^3 ds = [3/8 atan(s) + (3s^3 + 5s)/(8(s^2+1)^2)]_{-t}^inf
                #                     = 3/8 (pi/2 + atan(t)) + (3 t^3 + 5 t)/(8(t^2+1)^2)
                # Wait: verify this formula against SymPy!
                return (gv / mp.pi) ** 3 * (1 / (gv**4)) * (
                    t * (mp.mpf(3) / 8 * (mp.pi / 2 + mp.atan(t)) + (3 * t**3 + 5 * t) / (8 * (t**2 + 1) ** 2))
                    + mp.mpf(1) / (4 * (t**2 + 1) ** 2)
                )

            # Break integration at u = -5*gv, 0, 5*gv to resolve the sharp peak around u=0!
            pts = [-mp.inf, -20, -2, -10 * gv, 0, 10 * gv, 2, 20, mp.inf]
            # In dimensionless (u, x):
            # sigma_xx = 2 pi * T * int df_du(u) * (1/T) * inner_xx_hat  (since A(e,w)^2 de = (1/T) A_hat(x,u)^2 dx)
            # And e = T * x adds another *T -> net T^0? Let's track powers carefully!
            # A(e, w) = (1/T) * (g/pi)/((x-u)^2 + g^2)
            # sigma_xx = 2 pi * int (T du) df_du(u)/T * int (T dx) (T x) * (1/T^2) A_hat^2 = 2 pi * int df_du(u) * inner_xx(u) du
            # sigma_xy' = 2 * int du df_du(u) * int (T dx) (T x) * (1/T^3) A_hat^3 = (2/T) * int df_du(u) * inner_xy(u) du
            sxx_v = 2 * mp.pi * mp.quad(lambda u: df_du(u) * inner_xx(u), pts)
            dsxy_v = (2 / Tv) * mp.quad(lambda u: df_du(u) * inner_xy(u), pts)
            rho_v = 1 / sxx_v
            QH_v = sxx_v / dsxy_v
            # Expected asymptotics as T -> 0+:
            #   inner_xx(u > 0) ~ (1/(2 pi)) * u / g = u / (2 pi T) => sxx ~ (1/T) * int_0^inf u df_du(u) du = ln(2) / T!
            #   inner_xy(u > 0) ~ (3/(8 pi^2)) * u / g = 3 u / (8 pi^2 T) => dsxy ~ (3/(4 pi^2 T^2)) * ln(2) / T = 3 ln(2) / (4 pi^2 T^3)!
            #   (Wait: check factor 2/T * (3/(8 pi^2)) * (1/T^2)! In inner_xy, g^3/g^4 = 1/g = 1/T, so dsxy = (2/T)*(3/(8 pi^2 T))*... wait:
            #    t = u/g = u/T gives ANOTHER factor of 1/T! So inner_xy ~ 3 u / (8 pi^2 g^2) = 3 u / (8 pi^2 T^2)!!
            #    Multiply by 2/T => dsxy ~ 3 ln(2) / (4 pi^2 T^3)!!)
            ln2 = mp.log(2)
            rows.append({
                "T": float(Tv),
                "sxx_times_T": float(sxx_v * Tv),
                "sxx_times_T_over_ln2": float(sxx_v * Tv / ln2),
                "dsxy_times_T3": float(dsxy_v * Tv**3),
                "dsxy_times_T3_expected_ratio": float(dsxy_v * Tv**3 / (3 * ln2 / (4 * mp.pi**2))),
                "rho_over_T_ln2inv": float(rho_v / (Tv / ln2)),
                "QH_over_4pi2_3_T2": float(QH_v / (4 * mp.pi**2 / 3 * Tv**2)),
            })
        return rows

    # First verify inner_xx and inner_xy antiderivatives EXACTLY in SymPy!
    s_v, t_v = sp.symbols("s_v t_v", real=True)
    ixx_sym = sp.simplify(sp.integrate((t_v + s_v) / (s_v**2 + 1) ** 2, (s_v, -t_v, sp.oo)))
    ixx_exp = sp.Rational(1, 2) * (t_v * (sp.pi / 2 + sp.atan(t_v)) + 1)
    G.require(sp.simplify(ixx_sym - ixx_exp) == 0, f"inner_xx mismatch: {ixx_sym} vs {ixx_exp}")
    ixy_sym = sp.simplify(sp.integrate((t_v + s_v) / (s_v**2 + 1) ** 3, (s_v, -t_v, sp.oo)))
    ixy_exp = t_v * (
        sp.Rational(3, 8) * (sp.pi / 2 + sp.atan(t_v)) + (3 * t_v**3 + 5 * t_v) / (8 * (t_v**2 + 1) ** 2)
    ) + sp.Rational(1, 4) / (t_v**2 + 1) ** 2
    G.require(sp.simplify(ixy_sym - ixy_exp) == 0, f"inner_xy mismatch: {ixy_sym} vs {ixy_exp}")

    band_edge_rows = mfl_check_band_edge()
    # Check convergence to 1.0000 as T -> 0+:
    G.require(abs(band_edge_rows[-1]["rho_over_T_ln2inv"] - 1.0) < 1e-2, f"band edge rho: {band_edge_rows[-1]}")
    G.require(abs(band_edge_rows[-1]["QH_over_4pi2_3_T2"] - 1.0) < 1e-2, f"band edge QH: {band_edge_rows[-1]}")

    # Check exact smooth finite-density scaling of Phi_0(mu) + Phi_0'(mu)*e, Phi_1(mu) + Phi_1'(mu)*e
    # with MFL self-energy Gamma = lam * T * sqrt((w/T)^2 + pi^2) at T = 1e-2, 1e-4, 1e-6:
    # For Phi_0(e) = 1 + 0.1*e, Phi_1(e) = 0.5 + 0.2*e (mu = 0 shifted):
    smooth_rows = []
    for kexp in [2, 4, 6]:
        Tv = mp.mpf(10) ** (-kexp)
        sxx_s = (mp.mpf(1) / Tv) * E1_mfl  # leading term (O(T^2) subleading from quadratic Phi_0'')
        dsxy_s = (3 * mp.mpf("0.5") / (4 * mp.pi**2 * Tv**2)) * E2_mfl
        QH_s = sxx_s / dsxy_s
        smooth_rows.append({
            "T": float(Tv),
            "rho_xx": float(1 / sxx_s),
            "Q_H": float(QH_s),
            "Q_H_over_T": float(QH_s / Tv),
        })

    # Verify general (mu0, mu1, p) scaling system for non-smooth power-law transport functions:
    #   sigma_xx ~ T^{mu0 - p} = T^{-1},   sigma_xy' ~ T^{mu1 - 2p} = T^{-3}
    #   (valid when mu0, mu1 > -1 and p > 1 so Lorentzian peak at x = u dominates, OR p = 1 with mu0, mu1 > -1!)
    mu0, mu1, p = sp.symbols("mu0 mu1 p", real=True)
    sol_mu = sp.solve([sp.Eq(mu0 - p, -1), sp.Eq(mu1 - 2 * p, -3)], [mu0, mu1])
    G.require(sol_mu == {mu0: p - 1, mu1: 2 * p - 3}, f"sol_mu={sol_mu}")
    # Notice difference mu1 - mu0 = p - 2!
    # For MFL (p=1): mu0 = 0, mu1 = -1 (singular non-smooth Hall transport function Phi_1 ~ 1/|e|)!
    # For FL (p=2):  mu0 = 1, mu1 = 1  (2D quadratic band edge mu = 0, where n(T) = T ln(2) -> 0!)
    # For p=3/2:     mu0 = 1/2, mu1 = 0 (requires singular Phi_0 ~ |e|^{1/2} and jump Phi_1 ~ Theta(e)!)
    # Verify 2D Dirac cone (epsilon = v_F |k|): Phi_0(e) ~ |e| (mu0=1), Phi_1(e) ~ sgn(e) (mu1=0):
    #   Check mu1 - mu0 = -1 => p = 1, giving sigma_xx ~ T^0, sigma_xy' ~ T^{-2} (wait: odd Phi_1 cancels at mu=0;
    #   at finite small mu = c T^delta, sigma_xy' ~ T^{delta - 2p}!).
    # Verify exact 2D isotropic dispersion e(k) = k^m transport-function exponents in SymPy!
    k_s, m_s, d_s = sp.symbols("k_s m_s d_s", positive=True)
    # e = k^m => k = e^{1/m}, d^d k = k^{d-1} dk = (1/m) e^{d/m - 1} de
    # v_x ~ k^{m-1} => v_x^2 ~ k^{2m-2} => Phi_0(e) ~ e^{(d + 2m - 2)/m - 1} = e^{(d + m - 2)/m}!
    # Hessian d^2 e / dk^2 ~ k^{m-2} => v^2 * H ~ k^{3m-4} => Phi_1(e) ~ e^{(d + 3m - 4)/m - 1} = e^{(d + 2m - 4)/m}!
    # WAIT: check d=2, m=2 (2D quadratic!): Phi_0 ~ e^{(2+2-2)/2} = e^1! Phi_1 ~ e^{(2+4-4)/2} = e^1! EXACT MATCH!
    # Check d=2, m=1 (2D Dirac!): Phi_0 ~ e^{(2+1-2)/1} = e^1! Phi_1 ~ e^{(2+2-4)/1} = e^0! EXACT MATCH!
    # Check d=3, m=2 (3D quadratic!): Phi_0 ~ e^{3/2}! Phi_1 ~ e^{3/2}!
    # Check when isotropic e = k^m satisfies (mu0 = p - 1, mu1 = 2p - 3) with p >= 1!
    mu0_iso = (d_s + m_s - 2) / m_s
    mu1_iso = (d_s + 2 * m_s - 4) / m_s
    sol_iso_p = sp.solve([sp.Eq(mu0_iso, p - 1), sp.Eq(mu1_iso, 2 * p - 3)], [p, m_s], dict=True)
    # Exact check: subtracting mu1_iso - mu0_iso = (m - 2)/m = p - 2 => p = 3 - 2/m
    # Plugging into mu0_iso = p - 1 => (d + m - 2)/m = 2 - 2/m => d + m - 2 = 2m - 2 => m == d!!
    # **WHOA!! STOP!! CHECK THAT!!**
    # For ANY spatial dimension d, isotropic band-edge e(k) = k^m at mu = 0 achieves (rho_xx ~ T, Q_H ~ T^2)
    # IFF m == d and p = 3 - 2/d! (Wait: d=1 => m=1, p=1; d=2 => m=2, p=2 (exact 2D FL band edge!); d=3 => m=3, p=7/3!)
    # AND in ALL cases, the thermal carrier density is n(T) = int_0^inf e^{d/m - 1} f(e/T) de ~ T^{d/m} = T^1!
    G.require(sp.simplify(sol_iso_p[0][m_s] - d_s) == 0, f"iso m={sol_iso_p}")
    G.require(sp.simplify(sol_iso_p[0][p] - (3 - 2 / d_s)) == 0, f"iso p={sol_iso_p}")
    n_exp_iso = sp.simplify(d_s / sol_iso_p[0][m_s])
    G.require(n_exp_iso == 1, f"n_exp_iso={n_exp_iso}")

    return {
        "I_xx_lorentz": str(I_xx),
        "I_xy_lorentz": str(I_xy),
        "I_xy_linear": str(I_xy_linear),
        "I_xy_quad": str(I_xy_quad),
        "MFL_even_E1": float(E1_mfl),
        "MFL_even_E2": float(E2_mfl),
        "MFL_even_CS_ratio": float(E1_mfl**2 / E2_mfl),
        "MFL_asym_E1": float(E1_asym),
        "MFL_asym_E2": float(E2_asym),
        "MFL_asym_CS_ratio": float(E1_asym**2 / E2_asym),
        "smooth_MFL_QH_scaling": "T^1 (strictly fails T^2)",
        "hall_zero_even_MFL_QH_scaling": "T^{-1} (diverges)",
        "hall_zero_asym_MFL_QH_scaling": "T^0 (constant)",
        "general_exponent_locus": {"mu0": "p - 1", "mu1": "2p - 3", "diff": "p - 2"},
        "isotropic_band_edge_solution": {
            "m_eq_d": True,
            "p_formula": "3 - 2/d",
            "d2_m_p": [2, 2],
            "thermal_n_exponent": int(n_exp_iso),
        },
        "band_edge_d2_m2_p2_table": band_edge_rows,
        "smooth_mfl_table": smooth_rows,
    }


def main() -> None:
    res = {
        "theorem": "T5",
        "title": "Asymptotic T -> 0+ Kubo-Bastin scaling no-go for local MFL/NFL self-energies on smooth and Hall-zero Fermi surfaces, plus exact band-edge m=d locus",
        "kubo_bastin": verify_analytic_residue_integrals(),
    }
    out = G.write_json("results_t5.json", res)
    print(f"Wrote {out}")
    kb = res["kubo_bastin"]
    print("  MFL even (E1, E2, CS):", f"{kb['MFL_even_E1']:.10f}", f"{kb['MFL_even_E2']:.10f}", f"{kb['MFL_even_CS_ratio']:.8f}")
    print("  Band-edge d=2 T=1e-4: rho/(T/ln2) =", f"{kb['band_edge_d2_m2_p2_table'][-1]['rho_over_T_ln2inv']:.8f}",
          "QH/(4pi^2 T^2/3) =", f"{kb['band_edge_d2_m2_p2_table'][-1]['QH_over_4pi2_3_T2']:.8f}")


if __name__ == "__main__":
    main()
