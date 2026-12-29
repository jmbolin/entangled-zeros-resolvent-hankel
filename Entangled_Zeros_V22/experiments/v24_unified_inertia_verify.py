"""
v24_unified_inertia_verify.py
Entangled Zeros V24 — 400-Bit FLINT/Arb Verification of:
  1. Tighter unconditional strip bound |4/9 - r_rho| <= 4/9 (yielding ||U_chi||_1 <= (4*sqrt(2)/9) b_0(chi),
     a 2.125x tightening over the triangle inequality (17*sqrt(2)/18) b_0(chi)).
  2. Unified Upper-Boundary Spectral Inertia Theorem (ind_-(U_chi) = N_C + N_R) on a mixed synthetic
     atom configuration containing:
       - 20 permitted on-line critical-line atoms (gamma = 3, 5, ..., 41),
       - 1 central zero at s = 1/2 (r = 4/9, multiplicity 2; contributes 0 negative directions),
       - 2 distinct non-real off-line complex quartets (multiplicities 1 and 3; N_C = 2),
       - 2 distinct real off-line reflection pairs (beta = 0.85 mult 1, beta = 0.65 mult 4; N_R = 2).
     Verifies via rigorous 400-bit FLINT/Arb LDL^T pivot signs that:
       - ind_-(H_0,d) stabilizes at N_C = 2 (blind to real off-line pairs),
       - ind_-(U_d)   stabilizes at N_C + N_R = 4 (exact combined count, independent of multiplicities
                      and central zero).
  3. Gapped-monomial vs gapped-Chebyshev comparison for chi_-4 at beta = 0.5001 (delta = 1e-4)
     across both baseline on-line mass b_0 and augmented mass b_0 + r_s.

Author: Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)
Date: December 29, 2026
"""

import hashlib
import json
import math
import platform
import sys
import time
from pathlib import Path
import flint


def verify_tighter_trace_bound():
    """
    Algebraic convex-quadratic proof verified in Arb:
    For any critical-strip zero r = x + i*y, 0 < x < 1/2 and y^2 <= (1/8) x^2, so
      |4/9 - r|^2 = (4/9 - x)^2 + y^2 <= (4/9 - x)^2 + (1/8) x^2 = (9/8) x^2 - (8/9) x + 16/81 =: q(x).
    Since q''(x) = 9/4 > 0, max_{x in [0, 1/2]} q(x) = max(q(0), q(1/2)).
    """
    flint.ctx.prec = 128
    c = flint.arb(4) / 9
    q0 = c * c
    x_hi = flint.arb("0.5")
    q_hi = (c - x_hi) ** 2 + (x_hi ** 2) / 8
    bound_ok = bool(q_hi.upper() < q0.lower())
    coeff_tight = (flint.arb(4) * flint.arb(2).sqrt()) / 9
    coeff_tri = (flint.arb(17) * flint.arb(2).sqrt()) / 18
    return {
        "q_at_0_exact": float(q0.mid()),
        "q_at_half_upper": float(q_hi.upper()),
        "strict_bound_abs_c_minus_r_le_4_over_9_certified": bound_ok,
        "tighter_trace_coeff_4_sqrt2_over_9": float(coeff_tight.mid()),
        "triangle_trace_coeff_17_sqrt2_over_18": float(coeff_tri.mid()),
        "improvement_factor": round(float((coeff_tri / coeff_tight).mid()), 4),
    }


def arb_ldl_inertia(mat):
    """Exact 400-bit FLINT/Arb LDL^T Sylvester inertia when all pivots exclude zero."""
    n = len(mat)
    L = [[flint.arb(0)] * n for _ in range(n)]
    P = []
    for i in range(n):
        for j in range(i + 1):
            v = mat[i][j]
            for k in range(j):
                v -= L[i][k] * L[j][k] * P[k]
            if i == j:
                P.append(v)
                L[i][j] = flint.arb(1)
            else:
                L[i][j] = v / P[j]
    neg = sum(1 for p in P if bool(p.upper() < flint.arb(0)))
    pos = sum(1 for p in P if bool(p.lower() > flint.arb(0)))
    indet = n - neg - pos
    return neg, pos, indet


def verify_synthetic_mixed_inertia():
    flint.ctx.prec = 600
    u0 = flint.arb(9) / 4
    c = flint.arb(4) / 9

    atoms = []
    for g_int in range(3, 43, 2):
        atoms.append((flint.acb(1) / (u0 + g_int * g_int), flint.arb(1)))
    # Central zero at s = 1/2 (r = 4/9) with analytic multiplicity 2
    atoms.append((flint.acb(c), flint.arb(2)))
    # 2 distinct non-real off-line quartets (multiplicities 1 and 3) -> N_C = 2
    for g_s, d_s, m in [("6", "0.2", 1), ("11", "0.15", 3)]:
        g, dl = flint.arb(g_s), flint.arb(d_s)
        r = flint.acb(1) / flint.acb(u0 + g * g - dl * dl, -2 * g * dl)
        atoms.append((r, flint.arb(m)))
        atoms.append((r.conjugate(), flint.arb(m)))
    # 2 distinct real off-line reflection pairs (multiplicities 1 and 4) -> N_R = 2
    for d_s, m in [("0.35", 1), ("0.15", 4)]:
        dl = flint.arb(d_s)
        atoms.append((flint.acb(1) / (u0 - dl * dl), flint.arb(m)))

    K = 48
    b = []
    for k in range(K + 1):
        s = flint.arb(0)
        for r, m in atoms:
            s += m * (r ** (k + 1)).real
        b.append(s)

    trajectory = {}
    for d in [2, 4, 8, 12, 16, 20, 24]:
        H0 = [[b[i + j] for j in range(d)] for i in range(d)]
        U = [[c * b[i + j] - b[i + j + 1] for j in range(d)] for i in range(d)]
        nh0, ph0, ih0 = arb_ldl_inertia(H0)
        nu, pu, iu = arb_ldl_inertia(U)
        trajectory[str(d)] = {
            "H0_neg": nh0,
            "H0_pos": ph0,
            "H0_indet": ih0,
            "U_neg": nu,
            "U_pos": pu,
            "U_indet": iu,
        }
        print(f"  d={d:2d} | ind_-(H0_d)={nh0} (indet={ih0}) [pred=2] | ind_-(U_d)={nu} (indet={iu}) [pred=4]")

    ok = (
        trajectory["20"]["H0_neg"] == 2 and trajectory["20"]["H0_indet"] == 0
        and trajectory["24"]["H0_neg"] == 2 and trajectory["24"]["H0_indet"] == 0
        and trajectory["20"]["U_neg"] == 4 and trajectory["20"]["U_indet"] == 0
        and trajectory["24"]["U_neg"] == 4 and trajectory["24"]["U_indet"] == 0
    )
    return {
        "N_C_true": 2,
        "N_R_true": 2,
        "central_zero_mult": 2,
        "predicted_ind_H0": 2,
        "predicted_ind_U": 4,
        "precision_bits": 600,
        "trajectory": trajectory,
        "exact_stabilization_verified": ok,
    }


def verify_gap_baselines_chi4():
    """Compare gapped-monomial vs gapped-Chebyshev bounds for chi_-4 at beta = 0.5001 (delta = 1e-4)."""
    u0 = 9.0 / 4.0
    b0_base = 0.07603084
    delta = 1.0e-4
    r_s = 1.0 / (u0 - delta * delta)
    b0_aug = b0_base + r_s
    gamma1 = 6.0209489
    t_max = u0 / (u0 + gamma1 * gamma1)
    Phi = ((1.0 + math.sqrt(1.0 - t_max)) ** 2) / t_max

    d_mono_base = 1.0 + math.log(u0 * u0 * b0_base / (delta * delta)) / (2.0 * math.log(1.0 / t_max))
    d_cheb_base = 1.0 + math.log(4.0 * u0 * u0 * b0_base / (delta * delta)) / (2.0 * math.log(Phi))
    d_mono_aug = 1.0 + math.log(u0 * u0 * b0_aug / (delta * delta)) / (2.0 * math.log(1.0 / t_max))
    d_cheb_aug = 1.0 + math.log(4.0 * u0 * u0 * b0_aug / (delta * delta)) / (2.0 * math.log(Phi))
    return {
        "t_max": round(t_max, 8),
        "inv_t_max": round(1.0 / t_max, 6),
        "Phi_t_max": round(Phi, 6),
        "base_speedup_ratio": round(Phi * t_max, 4),
        "gapped_monomial_bound_baseline": round(d_mono_base, 5),
        "gapped_monomial_sufficient_d": math.floor(d_mono_base) + 1,
        "gapped_chebyshev_bound_baseline": round(d_cheb_base, 5),
        "gapped_chebyshev_bound_augmented": round(d_cheb_aug, 5),
        "gapped_chebyshev_sufficient_d": math.floor(d_cheb_aug) + 1,
    }


def main():
    t0 = time.time()
    print("=== V24 UNIFIED UPPER-BOUNDARY SPECTRAL INERTIA & TIGHTER TRACE BOUND VERIFIER ===")
    trace_res = verify_tighter_trace_bound()
    print(f"  Tighter trace bound |4/9 - r_rho| <= 4/9 certified: {trace_res['strict_bound_abs_c_minus_r_le_4_over_9_certified']} (4*sqrt(2)/9 = {trace_res['tighter_trace_coeff_4_sqrt2_over_9']:.6f}, {trace_res['improvement_factor']}x tighter)")
    inertia_res = verify_synthetic_mixed_inertia()
    gap_res = verify_gap_baselines_chi4()
    print(f"  chi_-4 beta=0.5001 gap comparison: gapped monomial d>{gap_res['gapped_monomial_bound_baseline']} (d={gap_res['gapped_monomial_sufficient_d']}) vs gapped Chebyshev d>{gap_res['gapped_chebyshev_bound_baseline']} baseline / d>{gap_res['gapped_chebyshev_bound_augmented']} augmented (d={gap_res['gapped_chebyshev_sufficient_d']})")

    all_ok = bool(
        trace_res["strict_bound_abs_c_minus_r_le_4_over_9_certified"]
        and inertia_res["exact_stabilization_verified"]
        and gap_res["gapped_monomial_sufficient_d"] == 5
        and gap_res["gapped_chebyshev_sufficient_d"] == 4
    )
    out = {
        "suite": "Entangled Zeros V24 — Unified Upper-Boundary Spectral Inertia & Strip-Bound Verifier",
        "author": "Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)",
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "environment": {
            "python_version": sys.version.split()[0],
            "platform": platform.platform(),
            "flint_version": flint.__version__,
        },
        "provenance_sha256": {
            "v24_unified_inertia_verify.py": hashlib.sha256(Path(__file__).resolve().read_bytes()).hexdigest(),
        },
        "tighter_trace_bound": trace_res,
        "synthetic_mixed_inertia_400bit": inertia_res,
        "chi4_gap_baseline_comparison": gap_res,
        "elapsed_seconds": round(time.time() - t0, 3),
        "all_assertions_passed": all_ok,
    }
    out_path = Path(__file__).resolve().parent / "v24_unified_inertia_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path} in {out['elapsed_seconds']}s | ALL V24 ASSERTIONS PASSED: {all_ok}")
    if not all_ok:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
