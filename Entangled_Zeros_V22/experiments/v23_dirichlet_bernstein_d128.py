"""
v23_dirichlet_bernstein_d128.py
Entangled Zeros V23 — Non-Circular Direct Bernstein-Ellipse Contour Certifier
for ALL 9 Primitive Dirichlet L-Functions at d = 128 (Full Hausdorff Triple H_0, H_1, H_upper)

Completes all 10 completed L-functions at d = 128 when paired with v23_bernstein_chebyshev_prototype.py (zeta):
  q in {3, 4, 5, 7, 8, 12}: chi_-3, chi_-4, chi_5, chi_{5,2}*bar(chi_{5,2}),
  chi_-7, chi_{7,2}*bar(chi_{7,2}), chi_-8, chi_8, chi_12.

Non-Circular Proof Architecture (Zero GRH Assumption, Zero External Zero Tables):
  For each primitive character chi mod q (real: Xi_chi = xi(s, chi); complex: Xi_chi = xi(s, chi)*xi(s, bar(chi))):
  1. Xi_chi(s) is ENTIRE (P = 0 poles anywhere in C; primitive L(s, chi) is entire and its trivial zeros at
     s = -2k - a cancel all poles of Gamma((s + a)/2)), satisfying Xi_chi(1 - s) = Xi_chi(s) and
     Xi_chi(bar(s)) = bar(Xi_chi(s)).
  2. Part A (Unconditional Algebraic Critical-Strip Exclusion for |gamma| >= T_cut):
     For every critical-strip zero rho = 1/2 + delta + i*gamma (|delta| < 1/2) with |gamma| >= T_cut:
     A = 9/4 + gamma^2 - delta^2 > 2 + T_cut^2 = A_min and |B| = 2|gamma*delta| < |gamma|, forcing
     0 < x < 1/A_min and |y|/x < slope_max = T_cut / A_min (for T_cut >= sqrt(2)). On this triangle,
     the convex ellipse quadratic psi(x) = ((x - c)/a(rho_0))^2 + (slope_max * x / b(rho_0))^2
     is certified < 1 at both endpoints x = 0 and x = 1/A_min, proving EVERY zero with |gamma| >= T_cut
     (on-line or off-line) lies strictly inside E_{rho_0}.
  3. Part B (Self-Contained FLINT/Arb Argument Principle on Entire Xi_chi(s) for |gamma| <= T0 = T_cut + 0.05):
     Certifies inf |Xi_chi(s)| > 0 across adaptive outward Arb hulls lo.union(hi) on the quarter-boundary
     [1.5, 1.5 + i*T0] U [0.5 + i*T0, 1.5 + i*T0] (hence on all four sides by symmetry) and integrates
     pure rational Xi_chi'(s)/Xi_chi(s) via flint.acb.integral to enclose unique integer N_{Xi_chi}(T0) = 0
     (including Xi_chi(1/2) != 0, so G_chi(u) is holomorphic at u = 0).
  4. Complete-Circle Exact-Hull Envelope M_chi(rho_0):
     Adaptive bisection over [0, pi] with contiguous shared-endpoint outward hulls lo.union(hi) bounds
     M_chi(rho_0) = max_{|w|=rho_0} |f_chi(w)| on the entire circle |w| = rho_0 by conjugate symmetry.
  5. Direct Bernstein-Ellipse Extraction, 257-Moment Power-Series Cross-Audit, and Full d = 128 Triple:
     Evaluates b_tilde_0..b_tilde_256 directly on |w| = rho with exact one-sided Poisson aliasing widening
     (valid for all 0 <= k < N), verifies 257/257 interval overlap against independent high-precision Hurwitz
     power-series Chebyshev moments at s_0 = 2, and certifies strict positivity of (G_128^(0), G_128^(1), G_128^(upper)).

Author: Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)
Date: December 29, 2026
"""

import hashlib
import json
import os
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import flint


# Character table: (q, n_char, key, desc, T_cut_str, T0_str, R_inv, rho0_str, rho_str, N_pts, prec_bits)
DIRICHLET_V23_SPECS = [
    (3,  2,  "chi_-3",         "Real odd, Q(sqrt(-3))",                "7.8", "7.85", 57, "1.5", "4.2", 2816, 4400),
    (4,  3,  "chi_-4",         "Real odd, Q(i)",                       "5.8", "5.85", 32, "1.6", "4.6", 2816, 4600),
    (5,  4,  "chi_5",          "Real even, Q(sqrt(5))",                "6.4", "6.45", 39, "1.6", "4.6", 2816, 4400),
    (5,  2,  "chi_{5,2}_pair", "Complex odd order-4 conjugate pair",   "4.0", "4.05", 16, "1.8", "5.2", 2816, 4400),
    (7,  6,  "chi_-7",         "Real odd, Q(sqrt(-7))",                "4.3", "4.35", 18, "1.7", "5.2", 2816, 4800),
    (7,  2,  "chi_{7,2}_pair", "Complex even order-3 conjugate pair",  "4.1", "4.15", 17, "1.8", "5.2", 2816, 4400),
    (8,  3,  "chi_-8",         "Real odd, Q(sqrt(-2))",                "3.4", "3.45", 12, "1.9", "5.6", 2944, 4800),
    (8,  5,  "chi_8",          "Real even, Q(sqrt(2))",                "4.7", "4.75", 22, "1.8", "5.2", 2944, 4600),
    (12, 11, "chi_12",         "Real even, Q(sqrt(3))",                "3.6", "3.65", 13, "1.8", "5.6", 2944, 4800),
]


def make_char_tables(q: int, n_char: int, prec: int):
    flint.ctx.prec = prec
    chi = flint.dirichlet_char(q, n_char)
    if not chi.is_primitive():
        raise ValueError(f"Character ({q}, {n_char}) is not primitive")
    parity = int(chi.parity())
    is_real = bool(chi.is_real())
    q_acb = flint.acb(q)
    vals_chi = [(r, flint.acb(chi(r))) for r in range(1, q) if chi(r) != 0]
    char_sets = [vals_chi] if is_real else [vals_chi, [(r, v.conjugate()) for r, v in vals_chi]]
    return chi, parity, is_real, q_acb, vals_chi, char_sets


def verify_dirichlet_pole_exclusion(
    q: int,
    n_char: int,
    T_cut_str: str,
    T0_str: str,
    R_inv: int,
    rho0_str: str,
):
    """
    Certify unconditionally (zero GRH assumption, zero zero tables) that f_chi(w) has
    NO poles on |w| >= rho_0:
      Part A: Algebraic convex-triangle exclusion for all |gamma| >= T_cut, |delta| < 1/2.
      Part B: Self-contained Arb Argument Principle on ENTIRE Xi_chi(s) (P = 0 poles) certifying N_{Xi}(T0) = 0.
    """
    t0 = time.time()
    flint.ctx.prec = 128
    _, parity, is_real, q_acb, vals_chi, char_sets = make_char_tables(q, n_char, 128)
    R = flint.arb(1) / flint.arb(R_inv)
    c = R / 2
    rho0 = flint.arb(rho0_str)
    a = (R / 4) * (rho0 + flint.arb(1) / rho0)
    b = (R / 4) * (rho0 - flint.arb(1) / rho0)

    # Part A: T_cut >= sqrt(2) -> slope_max = T_cut / (2 + T_cut^2)
    T_cut = flint.arb(T_cut_str)
    if not bool(T_cut.lower() >= flint.arb(2).sqrt().upper()):
        raise ValueError("T_cut must be >= sqrt(2)")
    A_min = flint.arb(2) + T_cut * T_cut
    x_right = flint.arb(1) / A_min
    slope = T_cut / A_min
    lhs_at_0 = ((c / a) ** 2).upper()
    lhs_at_right = (((x_right - c) / a) ** 2 + ((slope * x_right) / b) ** 2).upper()
    lhs_max = lhs_at_0 if bool(lhs_at_0 > lhs_at_right) else lhs_at_right
    part_a_ok = bool(lhs_max < flint.arb(1))

    # Part B: Argument Principle on entire Xi_chi(s) over [-0.5, 1.5] x [-T0, T0]
    T0 = flint.arb(T0_str)
    log_qpi = (q_acb / flint.acb.pi()).log()
    log_q = q_acb.log()
    half = flint.acb("0.5")
    par_acb = flint.acb(parity)
    fracs = [(r, flint.acb(r) / q_acb) for r, _ in vals_chi]

    def Xi_acb(s_ball):
        s_shift = (s_ball + par_acb) * half
        pref = (s_shift * log_qpi).exp() * s_shift.gamma()
        q_pow = (s_ball * (-log_q)).exp()
        hz = {r: s_ball.zeta(fr) for r, fr in fracs}
        prod = flint.acb(1)
        for cvals in char_sets:
            acc = flint.acb(0)
            for r, v in cvals:
                acc += hz[r] * v
            prod *= pref * q_pow * acc
        return prod

    def dlog_Xi_s(s, analytic):
        flint.ctx.cap = 2
        s_ser = flint.acb_series([s, 1])
        q_pow = (s_ser * (-log_q)).exp()
        hz = {r: s_ser.zeta(fr) for r, fr in fracs}
        dig = ((s + par_acb) * half).digamma()
        total = flint.acb(0)
        for cvals in char_sets:
            acc = flint.acb_series([0])
            for r, v in cvals:
                acc = acc + hz[r] * v
            L_ser = q_pow * acc
            total += half * log_qpi + half * dig + L_ser[1] / L_ser[0]
        return total

    def certify_segment_nonzero(a_pt, b_pt, n_init=32):
        stack = [(flint.arb(j) / n_init, flint.arb(j + 1) / n_init, 0) for j in range(n_init)]
        min_abs = flint.arb("1e30")
        arcs = 0
        while stack:
            lo, hi, depth = stack.pop()
            if depth > 14:
                raise RuntimeError(f"Failed to certify Xi_chi != 0 on boundary for ({q}, {n_char})")
            tau = lo.union(hi)
            s_ball = a_pt + (b_pt - a_pt) * flint.acb(tau)
            val_abs = abs(Xi_acb(s_ball))
            arcs += 1
            if (not val_abs.is_finite()) or (not bool(val_abs.lower() > flint.arb(0))):
                mid = (lo + hi) * flint.arb("0.5")
                stack.append((lo, mid, depth + 1))
                stack.append((mid, hi, depth + 1))
            else:
                if bool(val_abs.lower() < min_abs):
                    min_abs = val_abs.lower()
        return min_abs, arcs

    min_vert, arcs_v = certify_segment_nonzero(flint.acb("1.5", 0), flint.acb("1.5", T0), n_init=32)
    min_horiz, arcs_h = certify_segment_nonzero(flint.acb("1.5", T0), flint.acb("0.5", T0), n_init=24)
    boundary_ok = bool(min_vert > flint.arb(0)) and bool(min_horiz > flint.arb(0))

    I_vert = flint.acb.integral(dlog_Xi_s, flint.acb("1.5", 0), flint.acb("1.5", T0), rel_tol=1e-9, abs_tol=1e-9)
    I_horiz = flint.acb.integral(dlog_Xi_s, flint.acb("1.5", T0), flint.acb("0.5", T0), rel_tol=1e-9, abs_tol=1e-9)
    N_zeros = (flint.arb(2) / flint.arb.pi()) * (I_vert + I_horiz).imag
    n_int = N_zeros.unique_fmpz()
    part_b_ok = boundary_ok and (n_int is not None) and (int(n_int) == 0)

    return {
        "part_a_lhs_at_0_upper": float(lhs_at_0),
        "part_a_lhs_at_right_upper": float(lhs_at_right),
        "part_a_ok": part_a_ok,
        "part_b_T0": float(T0.mid()),
        "part_b_min_abs_Xi_vert_lower": min_vert.str(6),
        "part_b_min_abs_Xi_horiz_lower": min_horiz.str(6),
        "part_b_arcs": arcs_v + arcs_h,
        "part_b_N_Xi_ball": N_zeros.str(6),
        "part_b_unique_int": int(n_int) if n_int is not None else None,
        "part_b_ok": part_b_ok,
        "unconditional_holomorphy_certified": bool(part_a_ok and part_b_ok),
        "elapsed_seconds": round(time.time() - t0, 3),
    }


def G_dirichlet_analytic(u: flint.acb, parity: int, q_acb: flint.acb, log_qpi: flint.acb, log_q: flint.acb, fracs, char_sets, prec: int) -> flint.acb:
    """Branch-cut-free evaluation of G_chi(u) = (d/du) log Xi_chi(1/2 + sqrt(u)) in Arb ball arithmetic."""
    flint.ctx.prec = prec
    flint.ctx.cap = 2
    if float(u.real.mid()) < 0.0:
        w_ser = flint.acb_series([-u, -1]).sqrt() * flint.acb(0, 1)
    else:
        w_ser = flint.acb_series([u, 1]).sqrt()
    half = flint.acb("0.5")
    s_ser = flint.acb_series([half]) + w_ser
    s0 = s_ser[0]
    ds = s_ser[1]
    q_pow = (s_ser * (-log_q)).exp()
    hz = {r: s_ser.zeta(fr) for r, fr in fracs}
    dig = ((s0 + flint.acb(parity)) * half).digamma()
    total = flint.acb(0)
    for cvals in char_sets:
        acc = flint.acb_series([0])
        for r, v in cvals:
            acc = acc + hz[r] * v
        L_ser = q_pow * acc
        total += (half * log_qpi + half * dig) * ds + (L_ser[1] / L_ser[0])
    return total


def estimate_M_dirichlet(q: int, n_char: int, R_inv: int, rho0_str: str, prec: int = 160):
    flint.ctx.prec = prec
    _, parity, _, q_acb, vals_chi, char_sets = make_char_tables(q, n_char, prec)
    log_qpi = (q_acb / flint.acb.pi()).log()
    log_q = q_acb.log()
    fracs = [(r, flint.acb(r) / q_acb) for r, _ in vals_chi]
    R = flint.arb(1) / flint.arb(R_inv)
    rho0 = flint.arb(rho0_str)
    u0 = flint.acb(9) / 4
    pi = flint.arb.pi()
    pts = [flint.arb(0)] + [(pi * j) / 48 for j in range(1, 48)] + [pi]
    stack = [(pts[j], pts[j + 1], 0) for j in range(48)]
    max_abs = flint.arb(0)
    evals = 0
    max_depth = 0
    while stack:
        lo, hi, depth = stack.pop()
        if depth > max_depth:
            max_depth = depth
        if depth > 14:
            raise RuntimeError(f"Failed to enclose inner-ellipse arc for ({q}, {n_char})")
        th_ball = lo.union(hi)
        w = rho0 * (flint.acb(0, 1) * th_ball).exp()
        winv = flint.acb(1) / w
        z = (R / 2) * (flint.acb(1) + flint.acb("0.5") * (w + winv))
        u = u0 - flint.acb(1) / z
        jac = (w - flint.acb(1)) / (w + flint.acb(1))
        fv = jac * G_dirichlet_analytic(u, parity, q_acb, log_qpi, log_q, fracs, char_sets, prec)
        a = abs(fv)
        evals += 1
        if (not a.is_finite()) or bool(a.rad() > flint.arb(2)):
            mid = (lo + hi) * flint.arb("0.5")
            stack.append((lo, mid, depth + 1))
            stack.append((mid, hi, depth + 1))
        else:
            up = a.upper()
            if bool(up > max_abs):
                max_abs = up
    return max_abs, evals, max_depth


def bernstein_dirichlet_moments(q: int, n_char: int, K: int, R_inv: int, rho0_str: str, rho_str: str, N_pts: int, prec: int, M_rho0: flint.arb):
    flint.ctx.prec = prec
    _, parity, _, q_acb, vals_chi, char_sets = make_char_tables(q, n_char, prec)
    log_qpi = (q_acb / flint.acb.pi()).log()
    log_q = q_acb.log()
    fracs = [(r, flint.acb(r) / q_acb) for r, _ in vals_chi]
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
        vals.append(jac * G_dirichlet_analytic(u, parity, q_acb, log_qpi, log_q, fracs, char_sets, prec))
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
    return bt


def compute_dirichlet_power_series_cheb(q: int, n_char: int, K: int, R_inv: int, T_coeffs, prec_ref: int = 4400):
    """Independent Hurwitz power-series reference at s_0 = 2 (zero contour integration)."""
    flint.ctx.prec = prec_ref
    flint.ctx.cap = K + 2
    a_val = flint.acb(3) / flint.acb(2)
    u0_val = a_val * a_val
    x_ser = flint.acb_series([0, 1])
    sqrt_u = a_val * ((flint.acb_series([1]) + x_ser * (flint.acb(1) / u0_val)).log() * flint.acb("0.5")).exp()
    s0 = flint.acb(2)
    s_ser = flint.acb_series([flint.acb("0.5")]) + sqrt_u
    t_ser = s_ser - flint.acb_series([s0])

    chi = flint.dirichlet_char(q, n_char)
    parity = int(chi.parity())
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
    log_L = (L_ser * (flint.acb(1) / L_ser[0])).log()
    log_xi = log_qpi + log_gam + log_L
    mult = flint.arb(1) if chi.is_real() else flint.arb(2)
    b = [mult * ((-1) ** k) * flint.arb(k + 1) * log_xi[k + 1].real for k in range(K)]

    r_inv = flint.arb(R_inv)
    bx = [b[m] * (r_inv ** m) for m in range(K)]
    bt = []
    for k in range(K):
        sv = flint.arb(0)
        for m, c in enumerate(T_coeffs[k]):
            sv += flint.arb(c) * bx[m]
        bt.append(sv)
    return bt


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


def derive_shifted_and_upper_cheb(bt0, R_inv: int):
    K_out = len(bt0) - 1
    R_quarter = flint.arb(1) / flint.arb(4 * R_inv)
    inv_u0 = flint.arb(4) / flint.arb(9)
    bt1, bt_up = [], []
    for k in range(K_out):
        km1 = 1 if k == 0 else (k - 1)
        v1 = R_quarter * (bt0[k + 1] + flint.arb(2) * bt0[k] + bt0[km1])
        bt1.append(v1)
        bt_up.append(inv_u0 * bt0[k] - v1)
    return bt1, bt_up


def build_cheb_gram(bt, d: int):
    norm = bt[0]
    half = flint.arb("0.5")
    return [[(bt[i + j] + bt[abs(i - j)]) * half / norm for j in range(d)] for i in range(d)]


def arb_ldl(mat):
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


def certify_one_dirichlet(spec):
    q, n_char, key, desc, T_cut_s, T0_s, R_inv, rho0_s, rho_s, N_pts, prec_bits = spec
    d = 128
    K = 2 * d + 1
    tc = time.time()
    T_coeffs = precompute_cheb_coeffs(K)

    pole_cert = verify_dirichlet_pole_exclusion(q, n_char, T_cut_s, T0_s, R_inv, rho0_s)
    M_rho0, env_arcs, env_depth = estimate_M_dirichlet(q, n_char, R_inv, rho0_s, prec=160)
    bt0 = bernstein_dirichlet_moments(q, n_char, K, R_inv, rho0_s, rho_s, N_pts, prec_bits, M_rho0)
    bt_ref = compute_dirichlet_power_series_cheb(q, n_char, K, R_inv, T_coeffs, prec_ref=5200)

    flint.ctx.prec = prec_bits
    all_overlap = True
    max_diff = flint.arb(0)
    for k in range(K):
        if not bt0[k].overlaps(bt_ref[k]):
            all_overlap = False
        df = abs(bt0[k] - bt_ref[k]).upper()
        if bool(df > max_diff):
            max_diff = df

    bt1, btu = derive_shifted_and_upper_cheb(bt0, R_inv)
    P0, ok0, f0 = arb_ldl(build_cheb_gram(bt0[: 2 * d], d))
    P1, ok1, f1 = arb_ldl(build_cheb_gram(bt1, d))
    Pu, oku, fu = arb_ldl(build_cheb_gram(btu, d))
    d0 = d if ok0 else (f0 - 1)
    d1 = d if ok1 else (f1 - 1)
    du = d if oku else (fu - 1)
    el = round(time.time() - tc, 2)
    char_ok = bool(pole_cert["unconditional_holomorphy_certified"] and all_overlap and ok0 and ok1 and oku)

    rec = {
        "modulus_q": q,
        "character_number": n_char,
        "description": desc,
        "scale_R_inv": R_inv,
        "rho0": rho0_s,
        "rho": rho_s,
        "quadrature_nodes_N": N_pts,
        "precision_bits": prec_bits,
        "pole_exclusion_certificate": pole_cert,
        "envelope_M_upper": M_rho0.str(8),
        "envelope_arcs": env_arcs,
        "envelope_max_depth": env_depth,
        "cross_audit_257_overlap": all_overlap,
        "cross_audit_max_abs_diff_upper": max_diff.str(6),
        "H0_certified_d128": bool(ok0),
        "H0_d_max": d0,
        "H0_p128_lower": P0[d0 - 1].lower().str(10),
        "H1_certified_d128": bool(ok1),
        "H1_d_max": d1,
        "H1_p128_lower": P1[d1 - 1].lower().str(10),
        "H_upper_certified_d128": bool(oku),
        "H_upper_d_max": du,
        "H_upper_p128_lower": Pu[du - 1].lower().str(10),
        "certified_all": char_ok,
        "elapsed_seconds": el,
    }
    return key, rec


def run_dirichlet_v23_d128():
    t_all = time.time()
    d = 128
    workers = min(len(DIRICHLET_V23_SPECS), max(1, (os.cpu_count() or 4) - 2))
    print(f"=== V23 NON-CIRCULAR DIRECT BERNSTEIN-ELLIPSE d = {d} SUITE (ALL 9 PRIMITIVE DIRICHLET L-FUNCTIONS, {workers} WORKERS) ===", flush=True)
    raw_results = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(certify_one_dirichlet, spec): spec[2] for spec in DIRICHLET_V23_SPECS}
        for fut in as_completed(futs):
            key, rec = fut.result()
            raw_results[key] = rec
            print(
                f"  [DONE] {key:15s} | Pole={rec['pole_exclusion_certificate']['unconditional_holomorphy_certified']} "
                f"(N_Xi={rec['pole_exclusion_certificate']['part_b_unique_int']}) | "
                f"M<={rec['envelope_M_upper']} | 257ov={rec['cross_audit_257_overlap']} "
                f"(diff<={rec['cross_audit_max_abs_diff_upper']}) | "
                f"H0={rec['H0_certified_d128']}(d={rec['H0_d_max']}) H1={rec['H1_certified_d128']}(d={rec['H1_d_max']}) "
                f"Hup={rec['H_upper_certified_d128']}(d={rec['H_upper_d_max']}) | {rec['elapsed_seconds']}s",
                flush=True,
            )

    results = {spec[2]: raw_results[spec[2]] for spec in DIRICHLET_V23_SPECS}
    all_ok = all(v["certified_all"] for v in results.values())
    total_el = round(time.time() - t_all, 2)
    out_obj = {
        "suite": "Entangled Zeros V23 — Non-Circular Direct Bernstein-Ellipse Full Hausdorff Triple Certifier (All 9 Primitive Dirichlet L-Functions at d = 128)",
        "author": "Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)",
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "environment": {
            "python_version": sys.version.split()[0],
            "platform": platform.platform(),
            "flint_version": flint.__version__,
            "parallel_workers": workers,
        },
        "provenance_sha256": {
            "v23_dirichlet_bernstein_d128.py": hashlib.sha256(Path(__file__).resolve().read_bytes()).hexdigest(),
        },
        "dimension": d,
        "dirichlet_L_functions_certified": sum(1 for v in results.values() if v["certified_all"]),
        "total_dirichlet_L_functions": len(results),
        "elapsed_seconds": total_el,
        "results": results,
        "all_assertions_passed": all_ok,
    }

    out_path = Path(__file__).resolve().parent / "v23_dirichlet_d128_results.json"
    out_path.write_text(json.dumps(out_obj, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved 9-character V23 d=128 certificate to {out_path} in {total_el}s", flush=True)
    print(f"ALL 9 DIRICHLET V23 d=128 ASSERTIONS PASSED: {all_ok}", flush=True)
    if not all_ok:
        raise SystemExit(2)


if __name__ == "__main__":
    run_dirichlet_v23_d128()
