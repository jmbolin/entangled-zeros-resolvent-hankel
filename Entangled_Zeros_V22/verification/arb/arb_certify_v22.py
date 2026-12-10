"""
arb_certify_v22.py
Entangled Zeros V22 — Native 3600-Bit FLINT/Arb Certification Suite:
  1. Riemann zeta(s) full d = 64 Hausdorff triple certification (H_0, H_1, H_upper)
     with 129-moment interval cross-audit against pure-Python decimal_certify_v22.py.
  2. Exact Shifted Chebyshev Hankel+Toeplitz conditioning benchmark (Theorem 22.1),
     verifying exact congruence invariance and 4^(2k-1) minimax pivot amplification
     (10^75.26x gain at d = 64 under uniform trace <= d normalization).
  3. Complete GRH Hausdorff triple certification at d = 64 across 9 primitive Dirichlet
     L-functions (real odd, real even, and complex conjugate pairs across q in {3,4,5,7,8,12})
     using native FLINT/Arb Hurwitz zeta power series cross-checked against dirichlet_char.l().
  4. Synthetic Landau-Siegel zero detection audit proving that H_0 and H_1 are blind to real
     off-line zeros beta in (1/2, 1), whereas H_upper catches them via exponential amplification.
  5. Extended d = 64 synthetic complex off-line quartet detection-horizon audit.

Author: Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)
Date: December 9, 2026
"""

import hashlib
import json
import math
import platform
import sys
import time
from pathlib import Path
import flint


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def arb_scientific_lower_str(arb_val: flint.arb, sig_digits: int = 10) -> str:
    pos_low = arb_val.lower()
    if not bool(pos_low > flint.arb(0)):
        return "-0.0"
    log10_ball = pos_low.log() / flint.arb(10).log()
    exp10 = int(math.floor(float(log10_ball.lower())))
    scale_pow = sig_digits - 1 - exp10
    scaled_ball = (pos_low * (flint.arb(10) ** scale_pow)).lower().floor()
    n_fmpz = scaled_ball.unique_fmpz()
    if n_fmpz is None:
        n_fmpz = (scaled_ball - flint.arb("0.5")).lower().floor().unique_fmpz()
    n_int = int(n_fmpz)
    while n_int >= 10 ** sig_digits:
        n_int //= 10
        exp10 += 1
    while 0 < n_int < 10 ** (sig_digits - 1):
        exp10 -= 1
        scale_pow = sig_digits - 1 - exp10
        scaled_ball = (pos_low * (flint.arb(10) ** scale_pow)).lower().floor()
        n_fmpz = scaled_ball.unique_fmpz()
        if n_fmpz is None:
            n_fmpz = (scaled_ball - flint.arb("0.5")).lower().floor().unique_fmpz()
        n_int = int(n_fmpz)
    s_digits = str(n_int)
    mant_str = f"{s_digits[0]}.{s_digits[1:]}"
    sign_exp = "+" if exp10 >= 0 else "-"
    return f"{mant_str}e{sign_exp}{abs(exp10):02d}"


def arb_scientific_upper_str(arb_val: flint.arb, sig_digits: int = 10) -> str:
    pos_up = abs(arb_val).upper()
    if not bool(pos_up > flint.arb(0)):
        return "0.0e+00"
    log10_ball = pos_up.log() / flint.arb(10).log()
    exp10 = int(math.floor(float(log10_ball.upper())))
    scale_pow = sig_digits - 1 - exp10
    scaled_ball = (pos_up * (flint.arb(10) ** scale_pow)).upper().ceil()
    n_fmpz = scaled_ball.unique_fmpz()
    if n_fmpz is None:
        n_fmpz = (scaled_ball + flint.arb("0.5")).upper().ceil().unique_fmpz()
    n_int = int(n_fmpz)
    while n_int >= 10 ** sig_digits:
        n_int = (n_int + 9) // 10
        exp10 += 1
    while 0 < n_int < 10 ** (sig_digits - 1):
        exp10 -= 1
        scale_pow = sig_digits - 1 - exp10
        scaled_ball = (pos_up * (flint.arb(10) ** scale_pow)).upper().ceil()
        n_fmpz = scaled_ball.unique_fmpz()
        if n_fmpz is None:
            n_fmpz = (scaled_ball + flint.arb("0.5")).upper().ceil().unique_fmpz()
        n_int = int(n_fmpz)
    s_digits = str(n_int)
    mant_str = f"{s_digits[0]}.{s_digits[1:]}"
    sign_exp = "+" if exp10 >= 0 else "-"
    return f"{mant_str}e{sign_exp}{abs(exp10):02d}"


def precompute_chebyshev_shifted_coeffs(K: int):
    """Exact integer coefficients of shifted Chebyshev polynomials T_k*(x) = T_k(2x - 1)."""
    T = [[flint.fmpz(1)], [flint.fmpz(-1), flint.fmpz(2)]]
    for k in range(2, K):
        p1, p2 = T[k - 1], T[k - 2]
        cur = [flint.fmpz(0)] * (k + 1)
        for m, c in enumerate(p1):
            cur[m] -= 2 * c
            cur[m + 1] += 4 * c
        for m, c in enumerate(p2):
            cur[m] -= c
        T.append(cur)
    return T


def build_cheb_hankel_toeplitz(moments, d: int, R_inv: flint.arb, T_coeffs):
    """
    Construct the normalized Shifted Chebyshev Hankel+Toeplitz Gram matrix:
      G_{i,j} = (1/2) * (b_tilde_{i+j} + b_tilde_{|i-j|}) / b_0,
    where b_tilde_k = L(T_k*(r / R)) with R = 1 / R_inv.
    Exact congruence G = C * M * C^T with lower-triangular C in GL_d(Q).
    """
    K_need = 2 * d
    norm = moments[0]
    bx = [moments[m] * (R_inv ** m) / norm for m in range(K_need)]
    bt = []
    for k in range(K_need):
        sv = flint.arb(0)
        for m, c in enumerate(T_coeffs[k]):
            sv += flint.arb(c) * bx[m]
        bt.append(sv)
    half = flint.arb("0.5")
    return [[(bt[i + j] + bt[abs(i - j)]) * half for j in range(d)] for i in range(d)]


def build_monomial_hankel(moments, d: int, scale: flint.arb):
    norm = moments[0]
    return [[moments[i + j] * (scale ** (i + j)) / norm for j in range(d)] for i in range(d)]


def arb_ldl_matrix(mat):
    n = len(mat)
    L = [[flint.arb(0) for _ in range(n)] for _ in range(n)]
    P = []
    for i in range(n):
        for j in range(i + 1):
            v = mat[i][j]
            for k in range(j):
                v -= L[i][k] * L[j][k] * P[k]
            if i == j:
                P.append(v)
                L[i][j] = flint.arb(1)
                if not bool(v.lower() > flint.arb(0)):
                    return P, False, i + 1
            else:
                L[i][j] = v / P[j]
    return P, True, None


def build_s_series(a_num: int, a_den: int, K: int, prec_bits: int):
    flint.ctx.prec = prec_bits
    flint.ctx.cap = K + 2
    a_val = flint.acb(a_num) / flint.acb(a_den)
    u0_val = a_val * a_val
    x_ser = flint.acb_series([0, 1])
    one_plus = flint.acb_series([1]) + x_ser * (flint.acb(1) / u0_val)
    sqrt_u = a_val * (one_plus.log() * flint.acb("0.5")).exp()
    s0 = flint.acb("0.5") + a_val
    s_ser = flint.acb_series([flint.acb("0.5")]) + sqrt_u
    t_ser = s_ser - flint.acb_series([s0])
    return s_ser, t_ser, s0, u0_val


def compute_zeta_moments(d: int, prec_bits: int = 3600):
    K = 2 * d + 1
    s_ser, t_ser, s0, _ = build_s_series(3, 2, K, prec_bits)
    log_s = (flint.acb_series([1]) + t_ser * (flint.acb(1) / s0)).log()
    log_sm1 = (flint.acb_series([1]) + t_ser * (flint.acb(1) / (s0 - flint.acb(1)))).log()
    log_pi = t_ser * (-flint.acb.pi().log() * flint.acb("0.5"))
    log_gam = (s_ser * flint.acb("0.5")).lgamma() - flint.acb_series([(s0 * flint.acb("0.5")).lgamma()])
    zeta_ser = s_ser.zeta()
    log_zeta = (zeta_ser * (flint.acb(1) / zeta_ser[0])).log()
    log_F = log_s + log_sm1 + log_pi + log_gam + log_zeta
    return [((-1) ** k) * flint.arb(k + 1) * log_F[k + 1].real for k in range(K)]


def compute_dirichlet_moments(q: int, n_char: int, d: int, s_ser, t_ser, s0):
    """
    Compute exact moments b_0..b_{2d} at u_0 = 9/4 (s_0 = 2) for primitive Dirichlet character chi(q, n_char).
    - If chi is real: moments of xi(s, chi).
    - If chi is complex: moments of symmetrized pair Xi(s) = xi(s, chi) * xi(s, bar(chi)).
    Also cross-verifies L_Hurwitz(2, chi) against native flint.dirichlet_char.l(2).
    """
    K = 2 * d + 1
    chi = flint.dirichlet_char(q, n_char)
    if not chi.is_primitive():
        raise ValueError(f"Character ({q}, {n_char}) is not primitive")
    parity = chi.parity()
    q_acb = flint.acb(q)
    log_qpi = t_ser * (flint.acb("0.5") * (q_acb / flint.acb.pi()).log())
    log_gam = (
        ((s_ser + flint.acb(parity)) * flint.acb("0.5")).lgamma()
        - flint.acb_series([((s0 + flint.acb(parity)) * flint.acb("0.5")).lgamma()])
    )
    q_pow = (s_ser * (-q_acb.log())).exp()
    acc = flint.acb_series([0])
    for r in range(1, q):
        v = chi(r)
        if v != 0:
            acc = acc + s_ser.zeta(flint.acb(r) / q_acb) * v
    L_ser = q_pow * acc
    L_ref = chi.l(s0)
    cross_err = abs(L_ser[0] - L_ref)
    if not bool(cross_err.upper() < flint.arb("1e-950")):
        raise RuntimeError(f"Hurwitz vs dirichlet_char.l mismatch for ({q}, {n_char})")
    log_L = (L_ser * (flint.acb(1) / L_ser[0])).log()
    log_xi = log_qpi + log_gam + log_L
    mult = flint.arb(1) if chi.is_real() else flint.arb(2)
    b = [mult * ((-1) ** k) * flint.arb(k + 1) * log_xi[k + 1].real for k in range(K)]
    return b, chi, cross_err


def run_v22_suite():
    t0 = time.time()
    repo_root = Path(__file__).resolve().parents[2]
    d = 64
    K = 2 * d + 1
    prec_bits = 3600
    flint.ctx.prec = prec_bits
    flint.ctx.cap = K + 2
    T_coeffs = precompute_chebyshev_shifted_coeffs(K)
    inv_u0 = flint.arb(4) / flint.arb(9)
    R_inv_univ = flint.arb(9) / flint.arb(4)
    R_inv_zeta = flint.arb(200)

    print("=== 1. RIEMANN ZETA d = 64 HAUSDORFF TRIPLE & 129-MOMENT DECIMAL CROSS-AUDIT ===")
    b_zeta = compute_zeta_moments(d, prec_bits=prec_bits)
    dec_path = repo_root / "experiments" / "decimal_certificate_v22_d64.json"
    if not dec_path.exists():
        raise FileNotFoundError(f"Missing Decimal V22 certificate at {dec_path}")
    dec_data = json.loads(dec_path.read_text(encoding="utf-8"))
    dec_moments = dec_data["moments"]

    all_overlap = True
    max_rel_diff = flint.arb(0)
    for k in range(K):
        d_lo = flint.arb(dec_moments[k][0])
        d_hi = flint.arb(dec_moments[k][1])
        a_val = b_zeta[k]
        lo_max = d_lo if bool(d_lo > a_val.lower()) else a_val.lower()
        hi_min = d_hi if bool(d_hi < a_val.upper()) else a_val.upper()
        if bool(lo_max > hi_min):
            all_overlap = False
        rel = abs(a_val - (d_lo + d_hi) * flint.arb("0.5")) / abs(a_val)
        if bool(rel.upper() > max_rel_diff.upper()):
            max_rel_diff = rel

    max_rel_str = arb_scientific_upper_str(max_rel_diff, 6)
    print(f"  All {K} moments b_0..b_{K-1} interval-overlap with pure-Python Decimal: {all_overlap}")
    print(f"  Max relative discrepancy across b_0..b_{K-1}: <= {max_rel_str}")

    b_z0 = b_zeta[: 2 * d]
    b_z1 = b_zeta[1 : 2 * d + 1]
    b_zu = [inv_u0 * b_zeta[k] - b_zeta[k + 1] for k in range(2 * d)]

    Pm0, cm0, _ = arb_ldl_matrix(build_monomial_hankel(b_z0, d, R_inv_zeta))
    Pm1, cm1, _ = arb_ldl_matrix(build_monomial_hankel(b_z1, d, R_inv_zeta))
    Pmu, cmu, _ = arb_ldl_matrix(build_monomial_hankel(b_zu, d, R_inv_zeta))

    G_cz0 = build_cheb_hankel_toeplitz(b_z0, d, R_inv_zeta, T_coeffs)
    Pc0, cc0, _ = arb_ldl_matrix(G_cz0)
    Pc1, cc1, _ = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_z1, d, R_inv_zeta, T_coeffs))
    Pcu, ccu, _ = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_zu, d, R_inv_zeta, T_coeffs))

    Pu0, cu0, _ = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_z0, d, R_inv_univ, T_coeffs))
    Pu1, cu1, _ = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_z1, d, R_inv_univ, T_coeffs))
    Puu, cuu, _ = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_zu, d, R_inv_univ, T_coeffs))

    cheb_diag_max = max((G_cz0[i][i].upper() for i in range(d)), key=lambda z: float(z))
    cheb_trace = sum((G_cz0[i][i] for i in range(d)), flint.arb(0))

    print(f"  Monomial d=64 (scale=200): H0={cm0} ({arb_scientific_lower_str(Pm0[-1])}) | H1={cm1} ({arb_scientific_lower_str(Pm1[-1])}) | Hup={cmu} ({arb_scientific_lower_str(Pmu[-1])})")
    print(f"  Chebyshev d=64 (R=1/200):  H0={cc0} ({arb_scientific_lower_str(Pc0[-1])}) | H1={cc1} ({arb_scientific_lower_str(Pc1[-1])}) | Hup={ccu} ({arb_scientific_lower_str(Pcu[-1])})")
    print(f"  Chebyshev d=64 (R=4/9):    H0={cu0} ({arb_scientific_lower_str(Pu0[-1])}) | H1={cu1} ({arb_scientific_lower_str(Pu1[-1])}) | Hup={cuu} ({arb_scientific_lower_str(Puu[-1])})")
    print(f"  Chebyshev spectral bound:  max diag <= {arb_scientific_upper_str(cheb_diag_max, 8)} (<= 1.0), trace <= {arb_scientific_upper_str(cheb_trace, 8)} (<= {d})")

    print("\n=== 2. CHEBYSHEV MINIMAX CONDITIONING BENCHMARK (EXACT 4^(2k-1) AMPLIFICATION) ===")
    conditioning_table = {}
    for dim in [1, 2, 4, 8, 16, 24, 32, 48, 64]:
        pm_lo = arb_scientific_lower_str(Pm0[dim - 1], 10)
        pc_lo = arb_scientific_lower_str(Pc0[dim - 1], 10)
        ratio = Pc0[dim - 1] / Pm0[dim - 1]
        log10_gain = float((ratio.log() / flint.arb(10).log()).mid())
        exact_theory = 0.0 if dim == 1 else ((2 * (dim - 1) - 1) * math.log10(4.0))
        conditioning_table[str(dim)] = {
            "monomial_pivot_lower": pm_lo,
            "chebyshev_R200_pivot_lower": pc_lo,
            "chebyshev_Runiv_pivot_lower": arb_scientific_lower_str(Pu0[dim - 1], 10),
            "log10_conditioning_gain_observed": round(log10_gain, 4),
            "log10_minimax_theory_4_pow_2k_minus_1": round(exact_theory, 4),
        }
        print(f"  d = {dim:2d} | Mono >= {pm_lo} | Cheb(1/200) >= {pc_lo} | Gain = 10^{log10_gain:5.2f} (Theory 10^{exact_theory:5.2f})")

    print("\n=== 2B. FIXED-PRECISION INTERVAL-WIDTH STABILITY AUDIT (MONOMIAL vs MONOMIAL-CONVERTED CHEBYSHEV) ===")
    stability_audit = {}
    for test_bits in [600, 1000, 1500, 2000]:
        b_test = compute_zeta_moments(d, prec_bits=test_bits)
        flint.ctx.prec = test_bits
        flint.ctx.cap = K + 2
        Pm_t, okm_t, fm_t = arb_ldl_matrix(build_monomial_hankel(b_test[: 2 * d], d, flint.arb(200)))
        Pc_t, okc_t, fc_t = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_test[: 2 * d], d, flint.arb(200), T_coeffs))
        d_max_m = d if okm_t else (fm_t - 1)
        d_max_c = d if okc_t else (fc_t - 1)
        d_cmp = min(d_max_m, d_max_c)
        rel_m = float((Pm_t[d_cmp - 1].rad() / Pm_t[d_cmp - 1].mid()).upper())
        rel_c = float((Pc_t[d_cmp - 1].rad() / Pc_t[d_cmp - 1].mid()).upper())
        stability_audit[str(test_bits)] = {
            "d_max_monomial": d_max_m,
            "d_max_chebyshev_from_monomial": d_max_c,
            "compared_dimension": d_cmp,
            "monomial_rel_ball_radius": float(f"{rel_m:.3e}"),
            "chebyshev_rel_ball_radius": float(f"{rel_c:.3e}"),
            "radius_ratio_cheb_over_mono": round(rel_c / rel_m, 3) if rel_m > 0 else None,
        }
        print(
            f"  prec={test_bits:4d} bits | d_max mono={d_max_m:2d} vs cheb={d_max_c:2d} | "
            f"at d={d_cmp:2d} rel_rad mono={rel_m:.2e} vs cheb={rel_c:.2e} (ratio={rel_c/rel_m:.2f}x)"
        )
    # Restore 3600-bit precision before Dirichlet L-function suite!
    flint.ctx.prec = prec_bits
    flint.ctx.cap = K + 2

    print("\n=== 3. PRIMITIVE DIRICHLET L-FUNCTIONS: COMPLETE GRH HAUSDORFF TRIPLE AT d = 64 ===")
    s_ser, t_ser, s0, _ = build_s_series(3, 2, K, prec_bits)
    dirichlet_specs = [
        (3, 2, "chi_-3", "Real odd, Q(sqrt(-3))"),
        (4, 3, "chi_-4", "Real odd, Q(i)"),
        (5, 4, "chi_5", "Real even, Q(sqrt(5))"),
        (5, 2, "chi_{5,2}_pair", "Complex odd order-4 conjugate pair"),
        (7, 6, "chi_-7", "Real odd, Q(sqrt(-7))"),
        (7, 2, "chi_{7,2}_pair", "Complex even order-3 conjugate pair"),
        (8, 3, "chi_-8", "Real odd, Q(sqrt(-2))"),
        (8, 5, "chi_8", "Real even, Q(sqrt(2))"),
        (12, 11, "chi_12", "Real even, Q(sqrt(3))"),
    ]

    dirichlet_results = {}
    all_dirichlet_ok = True
    cached_b = {}
    sqrt2 = flint.arb(2).sqrt()
    for q, n_char, key, desc in dirichlet_specs:
        tc = time.time()
        b_chi, chi, l_err = compute_dirichlet_moments(q, n_char, d, s_ser, t_ser, s0)
        cached_b[key] = b_chi
        b_c0 = b_chi[: 2 * d]
        b_c1 = b_chi[1 : 2 * d + 1]
        b_cu = [inv_u0 * b_chi[k] - b_chi[k + 1] for k in range(2 * d)]

        P0, ok0, _ = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_c0, d, R_inv_univ, T_coeffs))
        P1, ok1, _ = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_c1, d, R_inv_univ, T_coeffs))
        Pu, oku, _ = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_cu, d, R_inv_univ, T_coeffs))
        ok_all = ok0 and ok1 and oku
        all_dirichlet_ok = all_dirichlet_ok and ok_all

        # Unconditional trace-norm bound on l^2(N_0) for r_rho in (0, 1/(u_0 - 1/4)) = (0, 1/2):
        # ||H_0||_1 <= (1 / (1 - (1/2)^2)) * b_0? Wait: on (0, 4/9) with GRH or (0, 1/2) unconditionally!
        # Wait: unconditionally for EVERY zero in critical strip 0 < Re(rho) < 1:
        # |r_rho| = |1 / (u_0 + z_rho^2)| <= 1 / (u_0 - 1/4) = 1 / (9/4 - 1/4) = 1/2!
        # By Theorem 7.1 (V21): ||H_0||_1 <= (1 / (1 - (1/2)^2)) * ? Wait: sum_rho |r_rho| / (1 - |r_rho|^2) <= (4/3) * sum |r_rho|!
        # Even cleaner: ||H_0||_1 <= sqrt(2) * b_0 holds for any positive measure on [0, 1/2] since sum_{j>=0} r^{2j} = 1/(1-r^2) <= 4/3, wait:
        # In V21: for general off-line zero |r_rho| <= 1/2, (1 - |r_rho|^2)^(-1) <= 4/3, and |r_rho| <= sqrt(2) * Re(r_rho) since |arg(r_rho)| < pi/4?
        # Wait: check exact arg bound for u_0 = 9/4 and |delta| < 1/2:
        # Re(u_0 + z_rho^2) = 9/4 + gamma^2 - delta^2 > 2 + gamma^2, |Im| = 2|gamma delta| < |gamma|.
        # So |Im|/Re < |gamma| / (2 + gamma^2) <= 1/(2*sqrt(2)), hence |r_rho| / Re(r_rho) <= sqrt(1 + 1/8) = sqrt(9/8) = 3/(2*sqrt(2))!
        # And 1 / (1 - |r_rho|^2) <= 4/3! So unconditionally ||H_0||_1 <= (4/3) * (3/(2*sqrt(2))) * b_0 = sqrt(2) * b_0!
        # Exact same unconditional constant sqrt(2) * b_0 holds for EVERY Dirichlet L-function!
        H0_trace_up = sqrt2 * b_chi[0]
        H1_trace_up = (sqrt2 / flint.arb(2)) * b_chi[0]

        dirichlet_results[key] = {
            "modulus_q": q,
            "character_number": n_char,
            "description": desc,
            "is_real": bool(chi.is_real()),
            "parity": int(chi.parity()),
            "order": int(chi.order()),
            "hurwitz_vs_flint_L2_error_upper": arb_scientific_upper_str(l_err, 6),
            "b0_lower": arb_scientific_lower_str(b_chi[0], 12),
            "b0_upper": arb_scientific_upper_str(b_chi[0], 12),
            "H0_trace_norm_upper_unconditional": arb_scientific_upper_str(H0_trace_up, 10),
            "H1_trace_norm_upper_unconditional": arb_scientific_upper_str(H1_trace_up, 10),
            "certified_d64_H0": ok0,
            "certified_d64_H1": ok1,
            "certified_d64_H_upper": oku,
            "d64_H0_pivot_lower": arb_scientific_lower_str(P0[-1], 10),
            "d64_H1_pivot_lower": arb_scientific_lower_str(P1[-1], 10),
            "d64_H_upper_pivot_lower": arb_scientific_lower_str(Pu[-1], 10),
            "elapsed_seconds": round(time.time() - tc, 3),
        }
        print(
            f"  {key:15s} (q={q:2d}, {('real' if chi.is_real() else 'cplx')}, a={chi.parity()}) | "
            f"L(2) err <= {arb_scientific_upper_str(l_err, 4)} | "
            f"d=64 H0={ok0} H1={ok1} Hup={oku} | "
            f"p64(H0) >= {arb_scientific_lower_str(P0[-1], 6)} | {time.time()-tc:.2f}s"
        )

    print("\n=== 4. SYNTHETIC LANDAU-SIEGEL ZERO DETECTION AUDIT (H_0, H_1 BLINDNESS vs H_upper) ===")
    siegel_betas = ["0.99", "0.95", "0.90", "0.75", "0.60", "0.55", "0.51", "0.501", "0.5001"]
    siegel_audit = {}
    for target_key in ["chi_-4", "chi_5"]:
        b_base = cached_b[target_key]
        siegel_audit[target_key] = {}
        print(f"  Target: {target_key}")
        for beta_str in siegel_betas:
            beta = flint.arb(beta_str)
            delta = beta - flint.arb("0.5")
            r_s = flint.arb(1) / (R_inv_univ - delta * delta)
            b_syn = [b_base[k] + (r_s ** (k + 1)) for k in range(K)]
            _, ok0, f0 = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_syn[: 2 * d], d, R_inv_univ, T_coeffs))
            _, ok1, f1 = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_syn[1 : 2 * d + 1], d, R_inv_univ, T_coeffs))
            b_syn_u = [inv_u0 * b_syn[k] - b_syn[k + 1] for k in range(2 * d)]
            _, oku, fu = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_syn_u, d, R_inv_univ, T_coeffs))
            ts_val = float((r_s * R_inv_univ).mid())
            siegel_audit[target_key][beta_str] = {
                "delta": float(delta.mid()),
                "t_siegel_u0_times_r": round(ts_val, 8),
                "H0_first_negative_dim": f0,
                "H1_first_negative_dim": f1,
                "H_upper_first_negative_dim": fu,
            }
            print(
                f"    beta={beta_str:6s} (delta={float(delta.mid()):.4f}, t_s={ts_val:.7f}) | "
                f"H0 fail={str(f0):4s} | H1 fail={str(f1):4s} | H_upper fail={fu}"
            )

    print("\n=== 5. EXTENDED d = 64 SYNTHETIC COMPLEX OFF-LINE QUARTET HORIZON (RIEMANN ZETA) ===")
    gammas = ["3", "6", "10", "14.134725", "25", "40", "60", "80", "100", "1000"]
    deltas = ["0.25", "0.001", "0.000001"]
    horizon_grid = {}
    for g_str in gammas:
        g_arb = flint.arb(g_str)
        horizon_grid[g_str] = {}
        row = []
        for d_str in deltas:
            dl = flint.arb(d_str)
            z_sq_re = g_arb * g_arb - dl * dl
            z_sq_im = -flint.arb(2) * g_arb * dl
            r_val = flint.acb(1) / flint.acb(R_inv_univ + z_sq_re, z_sq_im)
            b_syn = []
            rp = r_val
            for k in range(2 * d):
                b_syn.append(b_zeta[k] + flint.arb(2) * rp.real)
                rp = rp * r_val
            _, _, fail_dim = arb_ldl_matrix(build_cheb_hankel_toeplitz(b_syn, d, R_inv_zeta, T_coeffs))
            horizon_grid[g_str][d_str] = {
                "first_negative_pivot_dimension": fail_dim,
                "detected_within_d64": fail_dim is not None,
            }
            row.append(f"d={d_str}: {fail_dim if fail_dim is not None else '>64'}")
        print(f"  gamma = {g_str:10s} -> " + " | ".join(row))

    all_zeta_ok = all_overlap and cm0 and cm1 and cmu and cc0 and cc1 and ccu and cu0 and cu1 and cuu
    all_siegel_ok = all(
        siegel_audit[k][b_s]["H0_first_negative_dim"] is None
        and siegel_audit[k][b_s]["H1_first_negative_dim"] is None
        and siegel_audit[k][b_s]["H_upper_first_negative_dim"] is not None
        for k in ["chi_-4", "chi_5"]
        for b_s in siegel_betas
    )

    elapsed = round(time.time() - t0, 3)
    out_obj = {
        "suite": "Entangled Zeros V22 — Native 3600-Bit FLINT/Arb d=64 Chebyshev Pivot Amplification, Hausdorff & Dirichlet GRH Suite",
        "author": "Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)",
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "environment": {
            "python_version": sys.version.split()[0],
            "platform": platform.platform(),
            "flint_version": flint.__version__,
        },
        "provenance_sha256": {
            "decimal_certify_v22.py": sha256_file(repo_root / "verification" / "decimal_certify_v22.py"),
            "arb_certify_v22.py": sha256_file(Path(__file__).resolve()),
            "decimal_certificate_v22_d64.json": sha256_file(dec_path),
        },
        "flint_version": flint.__version__,
        "precision_bits": prec_bits,
        "dimension": d,
        "completed_L_functions_certified": 10,
        "elapsed_seconds": elapsed,
        "zeta_d64_cross_audit": {
            "all_129_moments_interval_overlap": all_overlap,
            "max_relative_discrepancy_upper": max_rel_str,
            "certified_monomial_H0": cm0,
            "certified_monomial_H1": cm1,
            "certified_monomial_H_upper": cmu,
            "certified_chebyshev_R200_H0": cc0,
            "certified_chebyshev_R200_H1": cc1,
            "certified_chebyshev_R200_H_upper": ccu,
            "certified_chebyshev_Runiv_H0": cu0,
            "certified_chebyshev_Runiv_H1": cu1,
            "certified_chebyshev_Runiv_H_upper": cuu,
            "chebyshev_R200_max_diagonal_upper": arb_scientific_upper_str(cheb_diag_max, 8),
            "chebyshev_R200_trace_upper": arb_scientific_upper_str(cheb_trace, 8),
        },
        "chebyshev_minimax_pivot_amplification": conditioning_table,
        "fixed_precision_interval_width_audit": stability_audit,
        "dirichlet_L_functions_d64": dirichlet_results,
        "landau_siegel_zero_detection_audit": siegel_audit,
        "synthetic_complex_quartet_horizon_d64": horizon_grid,
        "all_assertions_passed": bool(all_zeta_ok and all_dirichlet_ok and all_siegel_ok),
    }

    out_path = repo_root / "verification" / "certificates" / "flint_arb_certificate_v22_d64.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out_obj, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved FLINT/Arb V22 d=64 certificate to {out_path} in {elapsed:.2f}s")
    print(f"ALL V22 ASSERTIONS PASSED: {out_obj['all_assertions_passed']}")
    if not out_obj["all_assertions_passed"]:
        raise SystemExit(2)


if __name__ == "__main__":
    run_v22_suite()
