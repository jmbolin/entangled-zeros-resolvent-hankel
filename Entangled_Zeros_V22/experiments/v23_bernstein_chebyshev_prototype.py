"""
v23_bernstein_chebyshev_prototype.py
Entangled Zeros V23 — Non-Circular Direct Bernstein-Ellipse Contour Certifier
for Shifted Chebyshev Resolvent Moments (Riemann Zeta H_0, H_1, H_upper at d = 128)

Complete Non-Circular Holomorphy & Error-Budget Proof (Zero RH Assumption, Zero Zero Tables):
  1. Conformal Map & Integrand:
     Fix u_0 = 9/4 (s_0 = 2) and R = 1/180 (c = R/2 = 1/360). Under the Joukowsky map
       z(w) = (R/2) * (1 + (w + w^(-1))/2) = (R/4) * (w + 1)^2 / w,
     the exterior |w| >= rho_0 = 1.4 maps to the exterior of the Bernstein ellipse E_{1.4}
     enclosing [0, 1/180], with semi-axes a = (R/4)*(1.4 + 1/1.4) and b = (R/4)*(1.4 - 1/1.4).
     The contour integrand simplifies identically to
       f(w) := (w / z(w)) * G(u_0 - 1/z(w)) * (dz/dw) = ((w - 1) / (w + 1)) * G(u_0 - 1/z(w)),
     where G(u) = (d/du) log xi(1/2 + sqrt(u)) = (1/2) sum_rho (u + z_rho^2)^(-1).
  2. Unconditional Pole-Free Proof on |w| >= 1.4 (Two-Part Certificate):
     - Part A (Algebraic Critical-Strip Exclusion for |gamma| >= 14.0):
       For EVERY critical-strip zero rho = 1/2 + delta + i*gamma (|delta| < 1/2) with |gamma| >= 14:
       A = 9/4 + gamma^2 - delta^2 > 2 + gamma^2 >= 198, |B| = 2|gamma*delta| < |gamma|, so
       0 < x = Re(r_rho) < 1/198 and |y| = |Im(r_rho)| = (|B|/A)*x < (14/198)*x.
       On this triangle, the convex quadratic ((x - c)/a)^2 + ((14/198)*x/b)^2 attains its
       maximum at endpoints x = 0 (<= 0.8948 < 1) and x = 1/198 (<= 0.7396 < 1), proving
       EVERY critical-strip zero with |gamma| >= 14 lies strictly inside E_{1.4} (|w| < 1.4),
       WITHOUT assuming RH.
     - Part B (Self-Contained Arb Argument Principle Certificate for |gamma| <= 14.05):
       Using rigorous flint.acb.integral of (xi'/xi)(s) along the quarter-boundary of
       [-0.5, 1.5] x [-14.05, 14.05], we certify N(14.05) = 0 (unique integer 0, ball radius < 1e-8),
       proving xi(s) has NO zeros with |gamma| <= 14.05 (including s = 1/2, so G(u) is also
       holomorphic at u = 0).
     Combining Parts A and B proves unconditionally that f(w) is holomorphic on the entire
     closed exterior |w| >= 1.4 (including w = infinity, where f(infinity) = b_0).
  3. Exact One-Sided Poisson Aliasing Bound:
     Holomorphy on |w| >= 1.4 implies f(w) = b_0 + 2 * sum_{k>=1} b_tilde_k(R) * w^(-k) with
     ZERO positive powers of w. Enclosing M(1.4) = max_{|w|=1.4} |f(w)| via adaptive Arb
     interval bisection over [0, pi] gives |a_m| <= M(1.4) * 1.4^m and exact aliasing bound
       |a_hat_k^(N) - a_k| <= M(1.4) * 1.4^k * (1.4 / rho)^N / (1 - (1.4 / rho)^N),
     widened directly into every FLINT/Arb moment ball.
  4. Full Hausdorff Triple Without Extra Contour Integrals:
     Using the exact algebraic Chebyshev recurrence x * T_k*(x) = (1/4)(T_{k+1}* + 2 T_k* + T_{|k-1|}*),
     the shifted moments b_tilde_k^(1)(R) = (R/4)*(b_tilde_{k+1} + 2*b_tilde_k + b_tilde_{|k-1|})
     and upper-boundary moments b_tilde_k^(upper)(R) = (4/9)*b_tilde_k - b_tilde_k^(1) follow
     directly from 2*d + 1 moments b_tilde_0..b_tilde_{2d} with positive weights (zero cancellation).

Scope of Certification in This Script:
  - Target Function: Riemann zeta(s) ONLY (not Dirichlet L-functions; 10-function d = 64 triple
    remains in arb_certify_v22.py).
  - Benchmarks:
    (1) Non-circular pole-exclusion proof (algebraic triangle bound + Arb Argument Principle N(14.05)=0).
    (2) Direct 129-moment cross-audit vs V22.1 power-series moments at d = 64.
    (3) Same-precision, same-scale (R = 1/180) head-to-head audit at 600, 1000, 1500 bits comparing
        Monomial LDL^T, Monomial-Converted Chebyshev LDL^T, and Direct Bernstein-Ellipse Chebyshev LDL^T.
    (4) Extended d = 128 certification of the FULL Hausdorff triple (H_0, H_1, H_upper) for Riemann
        zeta(s) in the Shifted Chebyshev basis (R = 1/180) at 3600 bits (rho = 2.5, rho_0 = 1.4, N = 4096).

Author: Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)
Date: December 9, 2026
"""

import hashlib
import json
import platform
import sys
import time
from pathlib import Path
import flint


def verify_unconditional_pole_exclusion(R_inv: int = 180, rho0_str: str = "1.4", T0_str: str = "14.05"):
    """
    Certify unconditionally (zero RH assumption, zero external zero tables) that f(w) has
    NO poles on |w| >= rho_0 = 1.4:
      Part A: Convex-triangle algebraic bound proving every critical-strip zero with |gamma| >= 14
              lies strictly inside E_{1.4}.
      Part B: Self-contained Arb Argument Principle contour integral certifying N(14.05) = 0.
    """
    t0 = time.time()
    flint.ctx.prec = 128
    R = flint.arb(1) / flint.arb(R_inv)
    c = R / 2
    rho0 = flint.arb(rho0_str)
    a = (R / 4) * (rho0 + flint.arb(1) / rho0)
    b = (R / 4) * (rho0 - flint.arb(1) / rho0)

    # Part A: Convex quadratic ((x - c)/a)^2 + ((14/198)*x/b)^2 on x in [0, 1/198]
    x_right = flint.arb(1) / 198
    slope = flint.arb(14) / 198
    lhs_at_0 = ((c / a) ** 2).upper()
    lhs_at_right = (((x_right - c) / a) ** 2 + ((slope * x_right) / b) ** 2).upper()
    lhs_max = lhs_at_0 if bool(lhs_at_0 > lhs_at_right) else lhs_at_right
    part_a_ok = bool(lhs_max < flint.arb(1))

    # Part B: Arb Argument Principle around [-0.5, 1.5] x [-T0, T0]
    T0 = flint.arb(T0_str)

    def dlog_xi_s(s, analytic):
        flint.ctx.cap = 2
        s_ser = flint.acb_series([s, 1])
        z_ser = s_ser.zeta()
        # Pure rational division zeta'(s)/zeta(s) — avoids any complex log branch cut!
        dlog_z = z_ser[1] / z_ser[0]
        return (
            flint.acb(1) / s
            + flint.acb(1) / (s - 1)
            - flint.acb("0.5") * flint.acb.pi().log()
            + flint.acb("0.5") * (s * flint.acb("0.5")).digamma()
            + dlog_z
        )

    # Explicit boundary non-vanishing certification of the ENTIRE completed function xi(s) itself:
    #   xi(s) = (1/2) * s * (s - 1) * pi^(-s/2) * Gamma(s/2) * zeta(s).
    # Counting-function specification:
    #   Because xi(s) is ENTIRE (s - 1 cancels the simple pole of zeta(s) at s = 1; s cancels
    #   the pole of Gamma(s/2) at s = 0; trivial zeros of zeta at -2k cancel Gamma(s/2) poles),
    #   xi(s) has P = 0 poles inside R = [-0.5, 1.5] x [-14.05, 14.05].
    #   Therefore the Argument Principle integral of xi'(s)/xi(s) counts ONLY zeros of xi(s):
    #     N_xi(R) = Z_xi(R) - 0 = Z_zeta(R) = (Z_zeta(R) - P_zeta(R)) + 1.
    # By reflection xi(1 - s) = xi(s) and conjugation xi(bar(s)) = bar(xi(s)), certifying
    # inf |xi(s)| > 0 on the quarter-boundary [1.5, 1.5 + 14.05i] U [0.5 + 14.05i, 1.5 + 14.05i]
    # certifies non-vanishing on ALL FOUR SIDES of partial R.
    def xi_acb(s_ball):
        half = flint.acb("0.5")
        pi_pow = (s_ball * (-half * flint.acb.pi().log())).exp()
        return half * s_ball * (s_ball - flint.acb(1)) * pi_pow * (s_ball * half).gamma() * s_ball.zeta()

    def certify_segment_nonzero_xi(a_pt, b_pt, n_init=64):
        stack = [(flint.arb(j) / n_init, flint.arb(j + 1) / n_init, 0) for j in range(n_init)]
        min_abs_xi = flint.arb("1e30")
        min_abs_zeta = flint.arb("1e30")
        arcs = 0
        while stack:
            lo, hi, depth = stack.pop()
            if depth > 14:
                raise RuntimeError("Failed to certify non-vanishing of xi(s) on Argument Principle boundary segment")
            tau = lo.union(hi)
            s_ball = a_pt + (b_pt - a_pt) * flint.acb(tau)
            xi_abs = abs(xi_acb(s_ball))
            z_abs = abs(s_ball.zeta())
            arcs += 1
            if (not xi_abs.is_finite()) or (not bool(xi_abs.lower() > flint.arb(0))) or (not z_abs.is_finite()) or (not bool(z_abs.lower() > flint.arb(0))):
                mid = (lo + hi) * flint.arb("0.5")
                stack.append((lo, mid, depth + 1))
                stack.append((mid, hi, depth + 1))
            else:
                if bool(xi_abs.lower() < min_abs_xi):
                    min_abs_xi = xi_abs.lower()
                if bool(z_abs.lower() < min_abs_zeta):
                    min_abs_zeta = z_abs.lower()
        return min_abs_xi, min_abs_zeta, arcs

    min_xi_vert, min_z_vert, arcs_vert = certify_segment_nonzero_xi(flint.acb("1.5", 0), flint.acb("1.5", T0), n_init=64)
    min_xi_horiz, min_z_horiz, arcs_horiz = certify_segment_nonzero_xi(flint.acb("1.5", T0), flint.acb("0.5", T0), n_init=32)
    boundary_nonzero_ok = (
        bool(min_xi_vert > flint.arb(0))
        and bool(min_xi_horiz > flint.arb(0))
        and bool(min_z_vert > flint.arb(0))
        and bool(min_z_horiz > flint.arb(0))
    )

    I_vert = flint.acb.integral(dlog_xi_s, flint.acb("1.5", 0), flint.acb("1.5", T0), rel_tol=1e-10, abs_tol=1e-10)
    I_horiz = flint.acb.integral(dlog_xi_s, flint.acb("1.5", T0), flint.acb("0.5", T0), rel_tol=1e-10, abs_tol=1e-10)
    N_zeros = (flint.arb(2) / flint.arb.pi()) * (I_vert + I_horiz).imag
    n_int = N_zeros.unique_fmpz()
    part_b_ok = boundary_nonzero_ok and (n_int is not None) and (int(n_int) == 0)

    return {
        "counting_function": "Entire completed Riemann xi(s) = (1/2) s (s - 1) pi^(-s/2) Gamma(s/2) zeta(s)",
        "pole_handling": "xi(s) is entire (P = 0 poles in R): (s - 1) cancels the simple pole of zeta(s) at s = 1, s cancels the pole of Gamma(s/2) at s = 0, and trivial zeros of zeta at -2k cancel the remaining poles of Gamma(s/2). Thus N_xi(R) = Z_xi(R) = Z_zeta(R) = (Z_zeta(R) - P_zeta(R)) + 1.",
        "part_a_triangle_lhs_at_0_upper": float(lhs_at_0),
        "part_a_triangle_lhs_at_1_over_198_upper": float(lhs_at_right),
        "part_a_all_gamma_ge_14_strictly_inside_E_rho0": part_a_ok,
        "part_b_T0_certified": float(T0.mid()),
        "part_b_boundary_min_abs_xi_vert_lower": min_xi_vert.str(8),
        "part_b_boundary_min_abs_xi_horiz_lower": min_xi_horiz.str(8),
        "part_b_boundary_min_abs_zeta_vert_lower": min_z_vert.str(8),
        "part_b_boundary_min_abs_zeta_horiz_lower": min_z_horiz.str(8),
        "part_b_boundary_arcs_certified": arcs_vert + arcs_horiz,
        "part_b_boundary_strictly_nonzero_all_four_sides_by_symmetry": boundary_nonzero_ok,
        "part_b_argument_principle_N_xi_T0_ball": N_zeros.str(8),
        "part_b_unique_integer_zero_count_N_xi": int(n_int) if n_int is not None else None,
        "part_b_no_zeros_up_to_T0_certified": part_b_ok,
        "unconditional_holomorphy_on_exterior_certified": bool(part_a_ok and part_b_ok),
        "elapsed_seconds": round(time.time() - t0, 3),
    }


def G_zeta_analytic(u: flint.acb, prec: int) -> flint.acb:
    """Branch-cut-free evaluation of G(u) = (d/du) log xi(1/2 + sqrt(u)) in Arb ball arithmetic."""
    flint.ctx.prec = prec
    flint.ctx.cap = 2
    if float(u.real.mid()) < 0.0:
        w_ser = flint.acb_series([-u, -1]).sqrt() * flint.acb(0, 1)
    else:
        w_ser = flint.acb_series([u, 1]).sqrt()
    s_ser = flint.acb_series([flint.acb("0.5")]) + w_ser
    s0 = s_ser[0]
    ds = s_ser[1]
    z_ser = s_ser.zeta()
    # Pure rational derivative zeta'(s)/zeta(s) * (ds/du) — zero complex log branch cut!
    dlog_z = z_ser[1] / z_ser[0]
    return (
        flint.acb(1) / s0
        + flint.acb(1) / (s0 - 1)
        - flint.acb("0.5") * flint.acb.pi().log()
        + flint.acb("0.5") * (s0 * flint.acb("0.5")).digamma()
    ) * ds + dlog_z


def estimate_M_on_inner_ellipse(R_inv: int, rho0_str: str, prec: int = 192) -> tuple[flint.arb, int, int]:
    """
    Rigorous interval upper bound on M(rho_0) = max_{|w|=rho_0} |f(w)| via adaptive Arb
    bisection covering theta in [0, pi] with exact outward hulls lo.union(hi) (guaranteeing
    zero rounding gaps across [0, pi], hence across the full circle |w| = rho_0 by conjugation).
    """
    flint.ctx.prec = prec
    R = flint.arb(1) / flint.arb(R_inv)
    rho0 = flint.arb(rho0_str)
    u0 = flint.acb(9) / 4
    pi = flint.arb.pi()
    # Exact contiguous partition of [0, pi]: endpoints shared verbatim between neighbors
    pts = [flint.arb(0)] + [(pi * j) / 64 for j in range(1, 64)] + [pi]
    stack = [(pts[j], pts[j + 1], 0) for j in range(64)]
    max_abs = flint.arb(0)
    evals = 0
    max_depth = 0
    while stack:
        lo, hi, depth = stack.pop()
        if depth > max_depth:
            max_depth = depth
        if depth > 14:
            raise RuntimeError(f"Failed to enclose arc [{lo.str(5)}, {hi.str(5)}] on |w|={rho0_str}")
        # Exact outward Arb interval hull enclosing EVERY real theta in [lo, hi] including pi rounding
        th_ball = lo.union(hi)
        w = rho0 * (flint.acb(0, 1) * th_ball).exp()
        winv = flint.acb(1) / w
        z = (R / 2) * (flint.acb(1) + flint.acb("0.5") * (w + winv))
        u = u0 - flint.acb(1) / z
        # Exact simplified conformal Jacobian factor (w/z)*(dz/dw) = (w - 1)/(w + 1)
        jac = (w - flint.acb(1)) / (w + flint.acb(1))
        fv = jac * G_zeta_analytic(u, prec)
        a = abs(fv)
        evals += 1
        if (not a.is_finite()) or bool(a.rad() > flint.arb(1)):
            mid = (lo + hi) * flint.arb("0.5")
            stack.append((lo, mid, depth + 1))
            stack.append((mid, hi, depth + 1))
        else:
            up = a.upper()
            if bool(up > max_abs):
                max_abs = up
    if not (max_abs.is_finite() and bool(max_abs > flint.arb(0))):
        raise RuntimeError(f"Invalid inner-ellipse envelope M_rho0 = {max_abs}")
    return max_abs, evals, max_depth


def bernstein_cheb_moments_rigorous(
    K: int,
    R_inv: int,
    rho_str: str,
    N_pts: int,
    prec: int,
    rho0_str: str = "1.4",
    M_rho0: flint.arb = None,
):
    """
    Compute K Shifted Chebyshev moments b_tilde_0..b_tilde_{K-1} directly on |w| = rho,
    widening every ball by the exact one-sided Poisson aliasing bound from |w| = rho_0.
    """
    if M_rho0 is None:
        M_rho0, _, _ = estimate_M_on_inner_ellipse(R_inv, rho0_str, prec=192)
    flint.ctx.prec = prec
    R = flint.arb(1) / flint.arb(R_inv)
    rho = flint.arb(rho_str)
    rho0 = flint.arb(rho0_str)
    u0 = flint.acb(9) / 4
    pi = flint.arb.pi()
    half_N = N_pts // 2

    vals = []
    ws = []
    for j in range(half_N + 1):
        th = (flint.arb(2) * pi * j) / N_pts
        w = rho * (flint.acb(0, 1) * th).exp()
        winv = flint.acb(1) / w
        z = (R / 2) * (flint.acb(1) + flint.acb("0.5") * (w + winv))
        u = u0 - flint.acb(1) / z
        jac = (w - flint.acb(1)) / (w + flint.acb(1))
        vals.append(jac * G_zeta_analytic(u, prec))
        ws.append(w)

    ratio_N = (rho0 / rho) ** N_pts
    alias_base = M_rho0 * ratio_N / (flint.arb(1) - ratio_N)

    bt = []
    w_pows = [flint.acb(1) for _ in range(half_N + 1)]
    inv_N = flint.arb(1) / N_pts
    rho0_pow = flint.arb(1)
    for k in range(K):
        acc = (w_pows[0] * vals[0]).real + (w_pows[half_N] * vals[half_N]).real
        for j in range(1, half_N):
            acc += flint.arb(2) * (w_pows[j] * vals[j]).real
        factor = flint.arb(1) if k == 0 else flint.arb("0.5")
        val = acc * inv_N * factor
        err_k = (alias_base * rho0_pow * factor).upper()
        bt.append(val + flint.arb(0, err_k))
        rho0_pow = rho0_pow * rho0
        for j in range(half_N + 1):
            w_pows[j] = w_pows[j] * ws[j]
    return bt, M_rho0


def derive_shifted_and_upper_cheb_moments(bt0, R_inv: int):
    """
    Exact algebraic Chebyshev three-term recurrence (zero extra contour integrals, all positive weights):
      b_tilde_k^(1)(R) = L(r * T_k*(r/R)) = (R/4) * (b_tilde_{k+1} + 2*b_tilde_k + b_tilde_{|k-1|})
      b_tilde_k^(upper)(R) = (4/9) * b_tilde_k - b_tilde_k^(1)(R).
    Input bt0 must have length 2*d + 1; returns bt1 and bt_up of length 2*d.
    """
    K_out = len(bt0) - 1
    R_quarter = flint.arb(1) / flint.arb(4 * R_inv)
    inv_u0 = flint.arb(4) / flint.arb(9)
    bt1 = []
    bt_up = []
    for k in range(K_out):
        km1 = 1 if k == 0 else (k - 1)
        v1 = R_quarter * (bt0[k + 1] + flint.arb(2) * bt0[k] + bt0[km1])
        bt1.append(v1)
        bt_up.append(inv_u0 * bt0[k] - v1)
    return bt1, bt_up


def compute_zeta_monomial_moments(K: int, prec_bits: int):
    flint.ctx.prec = prec_bits
    flint.ctx.cap = K + 2
    a_val = flint.acb(3) / flint.acb(2)
    u0_val = a_val * a_val
    x_ser = flint.acb_series([0, 1])
    sqrt_u = a_val * ((flint.acb_series([1]) + x_ser * (flint.acb(1) / u0_val)).log() * flint.acb("0.5")).exp()
    s0 = flint.acb(2)
    s_ser = flint.acb_series([flint.acb("0.5")]) + sqrt_u
    t_ser = s_ser - flint.acb_series([s0])
    log_s = (flint.acb_series([1]) + t_ser * flint.acb("0.5")).log()
    log_sm1 = (flint.acb_series([1]) + t_ser).log()
    log_pi = t_ser * (-flint.acb.pi().log() * flint.acb("0.5"))
    log_gam = (s_ser * flint.acb("0.5")).lgamma() - flint.acb_series([flint.acb(1).lgamma()])
    zeta_ser = s_ser.zeta()
    log_zeta = (zeta_ser * (flint.acb(1) / zeta_ser[0])).log()
    log_F = log_s + log_sm1 + log_pi + log_gam + log_zeta
    return [((-1) ** k) * flint.arb(k + 1) * log_F[k + 1].real for k in range(K)]


def precompute_cheb_coeffs(K: int):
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


def convert_monomial_to_cheb(b, R_inv: int, T_coeffs):
    K = len(b)
    r_inv = flint.arb(R_inv)
    bx = [b[m] * (r_inv ** m) for m in range(K)]
    bt = []
    for k in range(K):
        sv = flint.arb(0)
        for m, c in enumerate(T_coeffs[k]):
            sv += flint.arb(c) * bx[m]
        bt.append(sv)
    return bt


def build_monomial_hankel(b, d: int, scale: int):
    norm = b[0]
    sc = flint.arb(scale)
    return [[b[i + j] * (sc ** (i + j)) / norm for j in range(d)] for i in range(d)]


def build_cheb_gram_from_bt(bt, d: int):
    norm = bt[0]
    half = flint.arb("0.5")
    return [[(bt[i + j] + bt[abs(i - j)]) * half / norm for j in range(d)] for i in range(d)]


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


def run_v23_suite():
    t0 = time.time()
    R_inv = 180
    rho0_str = "1.4"

    print("=== STEP 1: UNCONDITIONAL POLE-FREE EXTERIOR CERTIFICATE (R=1/180, rho_0=1.4, ZERO RH ASSUMPTION) ===")
    pole_cert = verify_unconditional_pole_exclusion(R_inv=R_inv, rho0_str=rho0_str, T0_str="14.05")
    print(
        f"  Part A (all |gamma|>=14, |delta|<1/2 inside E_1.4): max LHS <= {max(pole_cert['part_a_triangle_lhs_at_0_upper'], pole_cert['part_a_triangle_lhs_at_1_over_198_upper']):.6f} < 1 ({pole_cert['part_a_all_gamma_ge_14_strictly_inside_E_rho0']})"
    )
    print(
        f"  Part B (Entire xi(s) Argument Principle N_xi(14.05), P=0 poles): "
        f"inf|xi|_vert>={pole_cert['part_b_boundary_min_abs_xi_vert_lower']}, "
        f"inf|xi|_horiz>={pole_cert['part_b_boundary_min_abs_xi_horiz_lower']} ({pole_cert['part_b_boundary_arcs_certified']} arcs) | "
        f"N_xi={pole_cert['part_b_argument_principle_N_xi_T0_ball']} -> unique int {pole_cert['part_b_unique_integer_zero_count_N_xi']} ({pole_cert['part_b_no_zeros_up_to_T0_certified']}) in {pole_cert['elapsed_seconds']}s"
    )
    if not pole_cert["unconditional_holomorphy_on_exterior_certified"]:
        raise RuntimeError("Unconditional pole exclusion failed")

    M_rho0, arc_evals, max_arc_depth = estimate_M_on_inner_ellipse(R_inv, rho0_str, prec=192)
    print(f"  Rigorous inner-ellipse envelope M(rho_0=1.4, R=1/180) <= {M_rho0.str(8)} ({arc_evals} exact-hull arcs, max depth {max_arc_depth})")

    print("\n=== STEP 2: SAME-SCALE (R=1/180), SAME-PRECISION HEAD-TO-HEAD AUDIT (600, 1000, 1500 BITS) ===")
    d_audit = 64
    T_coeffs = precompute_cheb_coeffs(2 * d_audit + 1)
    head_to_head = {}
    for prec, N_pts in [(600, 1280), (1000, 2048), (1500, 3072)]:
        # 2a. Monomial LDL^T and Monomial-converted Chebyshev LDL^T at IDENTICAL prec and R=1/180
        tm = time.time()
        b_mono = compute_zeta_monomial_moments(2 * d_audit, prec)
        flint.ctx.prec = prec
        Pm, okm, fm = arb_ldl_matrix(build_monomial_hankel(b_mono, d_audit, R_inv))
        dmax_mono = d_audit if okm else (fm - 1)
        tm_el = round(time.time() - tm, 3)

        tconv = time.time()
        bt_conv = convert_monomial_to_cheb(b_mono, R_inv, T_coeffs)
        Pc, okc, fc = arb_ldl_matrix(build_cheb_gram_from_bt(bt_conv, d_audit))
        dmax_conv = d_audit if okc else (fc - 1)
        tconv_el = round(time.time() - tconv, 3)

        # 2b. Direct Bernstein-Ellipse Chebyshev LDL^T at IDENTICAL prec and R=1/180
        tb = time.time()
        bt_dir, _ = bernstein_cheb_moments_rigorous(2 * d_audit, R_inv, "2.0", N_pts, prec, rho0_str, M_rho0)
        flint.ctx.prec = prec
        Pb, okb, fb = arb_ldl_matrix(build_cheb_gram_from_bt(bt_dir, d_audit))
        dmax_dir = d_audit if okb else (fb - 1)
        rel_dir = float((Pb[dmax_dir - 1].rad() / Pb[dmax_dir - 1].mid()).upper())
        tb_el = round(time.time() - tb, 3)

        head_to_head[str(prec)] = {
            "scale_R_inv": R_inv,
            "d_max_monomial": dmax_mono,
            "d_max_converted_chebyshev": dmax_conv,
            "d_max_direct_bernstein": dmax_dir,
            "dimension_gain_over_monomial": dmax_dir - dmax_mono,
            "quadrature_nodes_N": N_pts,
            "direct_last_pivot_rel_radius": float(f"{rel_dir:.3e}"),
            "monomial_seconds": tm_el,
            "direct_bernstein_seconds": tb_el,
        }
        print(
            f"  prec={prec:4d} bits | Mono d_max={dmax_mono:2d} | ConvCheb d_max={dmax_conv:2d} | "
            f"DirectBernstein d_max={dmax_dir:2d} (+{dmax_dir - dmax_mono:2d} dims) | "
            f"rel_rad={rel_dir:.2e} | mono={tm_el}s vs dir={tb_el}s"
        )

    print("\n=== STEP 3: FULL 257-MOMENT DIRECT-VS-POWER-SERIES OVERLAP CROSS-AUDIT (ALL d=128 TRIPLE MOMENTS!) ===")
    prec_hi = 3600
    d128 = 128
    N128 = 4096
    rho128 = "2.5"
    tc128 = time.time()
    bt0_128, _ = bernstein_cheb_moments_rigorous(2 * d128 + 1, R_inv, rho128, N128, prec_hi, rho0_str, M_rho0)

    # Independent high-precision power-series cross-audit across ALL 257 moments b_tilde_0..b_tilde_256!
    tref = time.time()
    prec_ref = 4400
    T_coeffs_257 = precompute_cheb_coeffs(2 * d128 + 1)
    b_ref = compute_zeta_monomial_moments(2 * d128 + 1, prec_ref)
    flint.ctx.prec = prec_ref
    bt_ref = convert_monomial_to_cheb(b_ref, R_inv, T_coeffs_257)
    flint.ctx.prec = prec_hi
    all_257_overlap = True
    max_diff_257 = flint.arb(0)
    for k in range(2 * d128 + 1):
        if not bt0_128[k].overlaps(bt_ref[k]):
            all_257_overlap = False
        df = abs(bt0_128[k] - bt_ref[k]).upper()
        if bool(df > max_diff_257):
            max_diff_257 = df
    ref_el = round(time.time() - tref, 3)
    print(
        f"  ALL 257/257 moments (b_tilde_0..b_tilde_256) overlap Direct Bernstein vs 4400-bit Power Series: "
        f"{all_257_overlap} (max abs diff <= {max_diff_257.str(6)}, ref check {ref_el}s)"
    )

    print("\n=== STEP 4: RIEMANN ZETA FULL HAUSDORFF TRIPLE (H_0, H_1, H_upper) AT d = 128 (3600 BITS, R=1/180) ===")
    bt1_128, btu_128 = derive_shifted_and_upper_cheb_moments(bt0_128, R_inv)
    P0, ok0, f0 = arb_ldl_matrix(build_cheb_gram_from_bt(bt0_128[: 2 * d128], d128))
    P1, ok1, f1 = arb_ldl_matrix(build_cheb_gram_from_bt(bt1_128, d128))
    Pu, oku, fu = arb_ldl_matrix(build_cheb_gram_from_bt(btu_128, d128))
    el128 = round(time.time() - tc128, 3)

    d0_max = d128 if ok0 else (f0 - 1)
    d1_max = d128 if ok1 else (f1 - 1)
    du_max = d128 if oku else (fu - 1)
    rel0 = float((P0[d0_max - 1].rad() / P0[d0_max - 1].mid()).upper())
    rel1 = float((P1[d1_max - 1].rad() / P1[d1_max - 1].mid()).upper())
    relu = float((Pu[du_max - 1].rad() / Pu[du_max - 1].mid()).upper())
    print(f"  H_0    (d=128): certified={ok0} (d_max={d0_max}) | p_128 >= {P0[d0_max-1].lower().str(10)} | rel_rad={rel0:.2e}")
    print(f"  H_1    (d=128): certified={ok1} (d_max={d1_max}) | p_128 >= {P1[d1_max-1].lower().str(10)} | rel_rad={rel1:.2e}")
    print(f"  H_up   (d=128): certified={oku} (d_max={du_max}) | p_128 >= {Pu[du_max-1].lower().str(10)} | rel_rad={relu:.2e}")
    print(f"  Total d=128 triple runtime: {el128}s")

    all_ok = bool(
        pole_cert["unconditional_holomorphy_on_exterior_certified"]
        and bool(M_rho0 > flint.arb(0))
        and M_rho0.is_finite()
        and all_257_overlap
        and head_to_head["600"]["dimension_gain_over_monomial"] >= 8
        and head_to_head["1000"]["dimension_gain_over_monomial"] >= 8
        and head_to_head["1500"]["d_max_direct_bernstein"] == 64
        and ok0 and ok1 and oku
    )

    out = {
        "suite": "Entangled Zeros V23 — Non-Circular Direct Bernstein-Ellipse Full Hausdorff Triple Certifier (Riemann Zeta d=128)",
        "scope_statement": "Certified-computation prototype (pending independent third-party replay) certifying the Riemann zeta(s) Hausdorff triple (H_0, H_1, H_upper) at d = 128 in the Shifted Chebyshev basis (R = 1/180) at 3600 bits, with full 257-moment cross-audit against 4400-bit power-series Chebyshev moments. Does not extend to Dirichlet L-functions (certified at d = 64 in arb_certify_v22.py) and does not prove all-dimensions positivity.",
        "author": "Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)",
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "environment": {
            "python_version": sys.version.split()[0],
            "platform": platform.platform(),
            "flint_version": flint.__version__,
        },
        "provenance_sha256": {
            "v23_bernstein_chebyshev_prototype.py": hashlib.sha256(Path(__file__).resolve().read_bytes()).hexdigest(),
        },
        "unconditional_pole_exclusion_certificate": pole_cert,
        "inner_ellipse_envelope_M_rho0_1p4_R180_upper": M_rho0.str(8),
        "inner_ellipse_adaptive_arcs": arc_evals,
        "inner_ellipse_max_bisection_depth": max_arc_depth,
        "same_scale_head_to_head_R180": head_to_head,
        "cross_audit_all_257_moments_vs_4400bit_power_series": {
            "moments_audited": 2 * d128 + 1,
            "reference_precision_bits": prec_ref,
            "all_257_overlap": all_257_overlap,
            "max_abs_discrepancy_upper": max_diff_257.str(6),
            "reference_elapsed_seconds": ref_el,
        },
        "zeta_d128_hausdorff_triple_R180": {
            "target_function": "Riemann zeta(s) only",
            "basis": "Shifted Chebyshev (R = 1/180)",
            "dimension": d128,
            "precision_bits": prec_hi,
            "quadrature_nodes_N": N128,
            "rho": rho128,
            "rho0_envelope": rho0_str,
            "H0_certified_d128": bool(ok0),
            "H0_d_max": d0_max,
            "H0_p128_lower": P0[d0_max - 1].lower().str(10),
            "H0_rel_radius": float(f"{rel0:.3e}"),
            "H1_certified_d128": bool(ok1),
            "H1_d_max": d1_max,
            "H1_p128_lower": P1[d1_max - 1].lower().str(10),
            "H1_rel_radius": float(f"{rel1:.3e}"),
            "H_upper_certified_d128": bool(oku),
            "H_upper_d_max": du_max,
            "H_upper_p128_lower": Pu[du_max - 1].lower().str(10),
            "H_upper_rel_radius": float(f"{relu:.3e}"),
            "elapsed_seconds": el128,
        },
        "elapsed_seconds": round(time.time() - t0, 3),
        "all_assertions_passed": all_ok,
    }

    out_path = Path(__file__).resolve().parent / "v23_bernstein_prototype_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved non-circular V23 d=128 triple certificate to {out_path} in {out['elapsed_seconds']}s")
    print(f"ALL V23 NON-CIRCULAR ASSERTIONS PASSED: {all_ok}")
    if not all_ok:
        raise SystemExit(2)


if __name__ == "__main__":
    run_v23_suite()
