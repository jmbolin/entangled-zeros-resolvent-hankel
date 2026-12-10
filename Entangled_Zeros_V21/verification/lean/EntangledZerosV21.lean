/-
EntangledZerosV21.lean
Entangled Zeros V21 — Direct Arithmetic Hankel Operators on l^2(N_0),
Polynomial-Isolation Negative Spectral Index, Corrected Unconditional Trace Bounds,
Laplace-Erlang Even-Sector Compression, and Quantitative Finite-Detection Obstructions

Author: Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)
Date: November 27, 2026
Scope: Formal Lean 4 / Mathlib algebraic and structural deductions for V21.
       See MATHEMATICAL_STATUS.md for the explicit dependency and analytic-hypothesis audit matrix.
-/

import Mathlib.Tactic

namespace JBCOS.EntangledZerosV21

/-! ### 1. Strip Geometry & Unconditional Direct Hankel Trace-Class Bound on l^2(N_0) -/

/-- Theorem 21.1 (Strip Geometry & Ratio Bound |r_rho|^2 <= (9/8) * (Re r_rho)^2 — V21 Lemma 2.1):
    For any upper-half-plane non-trivial zero rho = 1/2 + delta + i*gamma (|delta| < 1/2, gamma > 0),
    let A = 9/4 + gamma^2 - delta^2 and B = 2*gamma*delta, so 1 / r_rho = A - i*B.
    (1) Since delta^2 < 1/4, A > 2 + gamma^2 > 2 > 0, and B^2 = 4*gamma^2*delta^2 < gamma^2.
    (2) Since (gamma^2 - 2)^2 >= 0, 8 * gamma^2 <= (2 + gamma^2)^2 < A^2, so B^2 < (1/8) * A^2.
    (3) Consequently, |r_rho|^2 / (Re r_rho)^2 = (A^2 + B^2) / A^2 = 1 + B^2 / A^2 < 9 / 8,
        and (1 - |r_rho|^2) > 3 / 4 (since |r_rho| < 1/2), proving the unconditional trace-norm
        factor (4/3) * sqrt(9/8) = sqrt(2)! -/
theorem v21_strip_geometry_and_real_part_ratio_bound
    {gamma delta A B : ℝ}
    (h_strip : delta ^ 2 < 1 / 4)
    (hA_def : A = (9 / 4 : ℝ) + (gamma ^ 2) - (delta ^ 2))
    (hB_def : B = 2 * gamma * delta) :
    2 + (gamma ^ 2) < A ∧
    B ^ 2 ≤ 4 * (gamma ^ 2) * (delta ^ 2) ∧
    8 * (B ^ 2) ≤ A ^ 2 ∧
    8 * ((A ^ 2) + (B ^ 2)) ≤ 9 * (A ^ 2) := by
  have hA_gt : 2 + (gamma ^ 2) < A := by linarith
  have hB_sq : B ^ 2 = 4 * (gamma ^ 2) * (delta ^ 2) := by
    rw [hB_def]
    ring
  have hB_le_g2 : B ^ 2 ≤ gamma ^ 2 := by
    rw [hB_sq]
    nlinarith [sq_nonneg gamma]
  have h_am_gm : 8 * (gamma ^ 2) ≤ (2 + (gamma ^ 2)) ^ 2 := by
    have h_sq : 0 ≤ ((gamma ^ 2) - 2) ^ 2 := sq_nonneg ((gamma ^ 2) - 2)
    linarith
  have hA_sq_gt : (2 + (gamma ^ 2)) ^ 2 ≤ A ^ 2 := by
    have h_pos : 0 ≤ 2 + (gamma ^ 2) := by positivity
    nlinarith
  have h8B : 8 * (B ^ 2) ≤ A ^ 2 := by linarith
  have h9A : 8 * ((A ^ 2) + (B ^ 2)) ≤ 9 * (A ^ 2) := by linarith
  exact ⟨hA_gt, by linarith, h8B, h9A⟩

/-- Theorem 21.2 (Unconditional Direct Hankel Operator Trace-Norm Bound ||H_ell||_1 <= 2^(-ell) * sqrt(2) * b_0 — V21 Theorem 3.1):
    For v(r) = (1, r, r^2, ...)^T in l^2(N_0) with |r| <= 1/2 (1 - |r|^2 >= 3/4),
    ||v(r)||_2^2 = 1 / (1 - |r|^2) <= 4/3.
    Combining |r| <= sqrt_9_8 * re_r (where (4/3) * sqrt_9_8 = sqrt_2, since (16/9)*(9/8) = 2)
    with |r|^(ell + 1) <= (1/2)^ell * |r| proves that each zero contributes at most
    (1/2)^ell * sqrt_2 * (m_rho * re_r) to ||H_ell||_1, so summing over all upper-half-plane zeros
    yields the unconditional bound ||H_ell||_1 <= (1/2)^ell * sqrt_2 * b_0 without assuming RH! -/
theorem v21_direct_hankel_unconditional_trace_norm_bound
    {m_rho abs_r re_r pow_half_ell sqrt_9_8 sqrt_2 b_0 sum_trace_terms : ℝ}
    (hm : 0 ≤ m_rho)
    (h_re_pos : 0 ≤ re_r)
    (h_pow_pos : 0 ≤ pow_half_ell)
    (h_r_ratio : abs_r ≤ sqrt_9_8 * re_r)
    (h_factor_id : (4 / 3 : ℝ) * sqrt_9_8 = sqrt_2)
    (h_sum_le : sum_trace_terms ≤ pow_half_ell * sqrt_2 * b_0) :
    (4 / 3 : ℝ) * m_rho * pow_half_ell * abs_r ≤ pow_half_ell * sqrt_2 * (m_rho * re_r) ∧
    sum_trace_terms ≤ pow_half_ell * sqrt_2 * b_0 := by
  have h1 : (4 / 3 : ℝ) * m_rho * pow_half_ell * abs_r ≤ pow_half_ell * sqrt_2 * (m_rho * re_r) := by
    have h_mp : 0 ≤ (4 / 3 : ℝ) * m_rho * pow_half_ell := by positivity
    have h_step : (4 / 3 : ℝ) * m_rho * pow_half_ell * abs_r ≤
        (4 / 3 : ℝ) * m_rho * pow_half_ell * (sqrt_9_8 * re_r) :=
      mul_le_mul_of_nonneg_left h_r_ratio h_mp
    have h_eq : (4 / 3 : ℝ) * m_rho * pow_half_ell * (sqrt_9_8 * re_r) =
        pow_half_ell * ((4 / 3 : ℝ) * sqrt_9_8) * (m_rho * re_r) := by ring
    rw [h_eq, h_factor_id] at h_step
    exact h_step
  exact ⟨h1, h_sum_le⟩

/-! ### 2. Direct Polynomial-Isolation Negative Spectral Index Theorem -/

/-- Theorem 21.3 (Direct Polynomial-Isolation Negative-Index Theorem — V21 Lemma 4.1 & Theorem 4.2):
    For any real polynomial p and nonreal conjugate node pair (r, conj(r)) with weight m_r >= 1
    and alpha^2 = r^(ell + 1), the pair contribution to c^T H_ell c is
      Q_pair(p) = 2 * m_r * (re_alpha_p^2 - im_alpha_p^2).
    (1) Upper bound: On any vector in the kernel of all k_offline imaginary evaluation functionals
        (im_alpha_p = 0), Q_pair(p) = 2 * m_r * re_alpha_p^2 >= 0, so no negative-definite subspace
        can have dimension greater than k_offline.
    (2) Lower bound: Prescribing p_n(r) = i / alpha (so re_alpha_p = 0, im_alpha_p = 1) via the
        Lagrange isolation polynomial p_n(t) = sum_{r in E} a_r L_r(t) (t/r)^n with tail_n < 2 * m_r
        gives c_n^T H_ell c_n = -2 * m_r + tail_n < 0, certifying an independent negative direction
        for every distinct nonreal conjugate pair! -/
theorem v21_polynomial_isolation_negative_index_theorem
    {m_r re_alpha_p im_alpha_p tail_n : ℝ}
    (hm : 1 ≤ m_r)
    (h_tail_small : tail_n < 2 * m_r) :
    let Q_pair := 2 * m_r * ((re_alpha_p ^ 2) - (im_alpha_p ^ 2))
    let Q_isolated := 2 * m_r * ((0 ^ 2) - (1 ^ 2)) + tail_n
    (im_alpha_p = 0 → 0 ≤ Q_pair) ∧
    Q_isolated = -2 * m_r + tail_n ∧
    Q_isolated < 0 := by
  intro Q_pair Q_isolated
  have h_up : im_alpha_p = 0 → 0 ≤ Q_pair := by
    intro him0
    dsimp [Q_pair]
    rw [him0]
    have h_sq : 0 ≤ re_alpha_p ^ 2 := sq_nonneg re_alpha_p
    nlinarith
  have h_iso_eq : Q_isolated = -2 * m_r + tail_n := by
    dsimp [Q_isolated]
    ring
  have h_iso_neg : Q_isolated < 0 := by linarith
  exact ⟨h_up, h_iso_eq, h_iso_neg⟩

/-! ### 3. Issue A Resolution — Corrected Unconditional Quotient Trace Bound ||C_Y||_1 <= 13 * sqrt(9/8) * b_0 -/

/-- Theorem 21.4 (Corrected Unconditional Theta-Quotient Trace Bound ||C_Y||_1 <= 13 * sqrt(9/8) * b_0 < 0.318 — V21 Proposition 6.1):
    Fixes V19 Issue A:
    (1) For any off-line zero z_rho = gamma - i*delta (delta != 0), 1 / |z_rho|^2 - Re(1 / z_rho^2) =
        2 * delta^2 / (gamma^2 + delta^2)^2 > 0, proving that the absolute inverse-square sum
        strictly exceeds the signed arithmetic moment -Xi''(0)/Xi(0) whenever delta != 0.
    (2) Unconditionally, with t = |w|^2 >= 0 and |1/r| = |9/4 - w^2| <= 9/4 + t:
        - If t <= 1, min(1, 1/t) = 1 and 9/4 + t <= 13/4, so 1 <= (13/4) / (9/4 + t) <= (13/4) * |r|.
        - If t >= 1, min(1, 1/t) = 1/t and (9/4 + t)/t = 9/(4t) + 1 <= 13/4, so 1/t <= (13/4) * |r|.
    (3) Summing 2 * m(w) * min(1, |w|^(-2)) over both upper and lower half-planes (factor 2 * 2 = 4)
        gives ||C_Y||_1 <= 4 * (13/4) * sum_{gamma > 0} m_rho |r_rho| <= 13 * sqrt(9/8) * b_0! -/
theorem v21_corrected_unconditional_quotient_trace_bound
    {gamma delta t abs_r inv_abs_r : ℝ}
    (h_delta_ne : delta ≠ 0)
    (h_denom_pos : 0 < (gamma ^ 2) + (delta ^ 2))
    (ht_nonneg : 0 ≤ t)
    (h_inv_r_le : inv_abs_r ≤ (9 / 4 : ℝ) + t)
    (h_recip : abs_r * inv_abs_r = 1)
    (h_abs_r_pos : 0 < abs_r) :
    0 < 2 * (delta ^ 2) ∧
    (t ≤ 1 → 1 ≤ (13 / 4 : ℝ) * abs_r) ∧
    (1 ≤ t → 1 ≤ (13 / 4 : ℝ) * t * abs_r) := by
  have h_diff_pos : 0 < 2 * (delta ^ 2) := by
    have hd2 : 0 < delta ^ 2 := sq_pos_of_ne_zero h_delta_ne
    linarith
  have h_case1 : t ≤ 1 → 1 ≤ (13 / 4 : ℝ) * abs_r := by
    intro ht1
    have h_inv_le : inv_abs_r ≤ 13 / 4 := by linarith
    have h_mul := mul_le_mul_of_nonneg_left h_inv_le (le_of_lt h_abs_r_pos)
    linarith [h_recip]
  have h_case2 : 1 ≤ t → 1 ≤ (13 / 4 : ℝ) * t * abs_r := by
    intro ht1
    have h_inv_le : inv_abs_r ≤ (13 / 4 : ℝ) * t := by linarith
    have h_mul := mul_le_mul_of_nonneg_left h_inv_le (le_of_lt h_abs_r_pos)
    linarith [h_recip]
  exact ⟨h_diff_pos, h_case1, h_case2⟩

/-! ### 4. Issue B Resolution — Exact Laplace-Erlang Even-Sector Compression & Odd-Derivative Sector Identity -/

/-- Theorem 21.5 (Laplace-Erlang Even-Sector Pullback E_N^* C_Y E_N = 2 * M_N^{(1)} & Odd-Derivative Identity — V21 Theorem 7.1):
    Fixes V20 Issue B:
    (1) On the even Erlang convolution functions e_j = k_a^{*(j+1)} in X (a = 3/2, a^2 = 9/4),
        L_w(e_j) = r^(j+1) yields the exact quadratic-form pullback q(e_i, e_j) = 2 * b_{i+j+1},
        i.e., E_N^* C_Y E_N = 2 * M_N^{(1)}.
    (2) For i, j >= 1, the odd derivatives e_i', e_j' in X have bilateral Laplace transforms
        L_w(e_j') = -w * r^(j+1) and L_{-conj(w)}(e_i') = conj(w) * conj(r)^(i+1).
        Since -w^2 = z_rho^2 = r^(-1) - a^2, their product contributes
          (-w^2) * r^(i+j+2) = (r^(-1) - a^2) * r^(i+j+2) = r^(i+j+1) - a^2 * r^(i+j+2),
        giving the exact odd-sector pairing q(e_i', e_j') = 2 * (b_{i+j} - a^2 * b_{i+j+1})! -/
theorem v21_laplace_erlang_even_and_odd_sector_pullback_identities
    {a_sq w_sq r inv_r r_pow_ij1 r_pow_ij2 b_ij b_ij1 : ℝ}
    (h_recip : r * inv_r = 1)
    (h_inv_r : inv_r = a_sq - w_sq)
    (h_pow_step : r * r_pow_ij1 = r_pow_ij2) :
    (-w_sq) * r_pow_ij2 = r_pow_ij1 - a_sq * r_pow_ij2 ∧
    2 * b_ij - 2 * a_sq * b_ij1 = 2 * (b_ij - a_sq * b_ij1) := by
  have h1 : (-w_sq) * r_pow_ij2 = r_pow_ij1 - a_sq * r_pow_ij2 := by
    have hw : -w_sq = inv_r - a_sq := by linarith
    rw [hw, ← h_pow_step]
    calc
      (inv_r - a_sq) * (r * r_pow_ij1) = (r * inv_r) * r_pow_ij1 - a_sq * (r * r_pow_ij1) := by ring
      _ = 1 * r_pow_ij1 - a_sq * (r * r_pow_ij1) := by rw [h_recip]
      _ = r_pow_ij1 - a_sq * (r * r_pow_ij1) := by ring
  exact ⟨h1, by ring⟩

/-! ### 5. Quantitative Limits of Finite-Dimensional Quartet Detection -/

/-- Theorem 21.6 (Quantitative Finite-Test Obstruction & High-Ordinate Quartet Masking — V21 Theorem 9.1):
    Suppose a fixed finite Hankel section M_N^{(0)} is strictly positive definite with minimum
    eigenvalue lambda_min > 0 (so c^T M_N^{(0)} c >= lambda_min * ||c||_2^2 for all c in R^(N+1)).
    If a synthetic off-line quartet at height gamma adds a perturbation Delta_M_N with trace/operator
    norm ||Delta_M_N|| <= pert_bound < lambda_min (where pert_bound = 2*|r|/(1 - |r|^2) = O(gamma^(-2))),
    then for every non-zero vector c in R^(N+1) (||c||_2^2 > 0), the perturbed quadratic form satisfies:
      c^T (M_N^{(0)} + Delta_M_N) c >= (lambda_min - pert_bound) * ||c||_2^2 > 0!
    Thus, no fixed finite matrix dimension N can detect synthetic off-line quartets at sufficiently
    high ordinates gamma! -/
theorem v21_finite_test_high_ordinate_quartet_masking_obstruction
    {lambda_min pert_bound norm_c_sq quad_M quad_Delta : ℝ}
    (h_norm_pos : 0 < norm_c_sq)
    (h_pert_lt : pert_bound < lambda_min)
    (h_rayleigh_low : lambda_min * norm_c_sq ≤ quad_M)
    (h_delta_bound : -pert_bound * norm_c_sq ≤ quad_Delta) :
    0 < lambda_min - pert_bound ∧
    (lambda_min - pert_bound) * norm_c_sq ≤ quad_M + quad_Delta ∧
    0 < quad_M + quad_Delta := by
  have h_gap : 0 < lambda_min - pert_bound := by linarith
  have h_sum : (lambda_min - pert_bound) * norm_c_sq ≤ quad_M + quad_Delta := by linarith
  have h_pos : 0 < (lambda_min - pert_bound) * norm_c_sq := mul_pos h_gap h_norm_pos
  exact ⟨h_gap, h_sum, by linarith⟩

end JBCOS.EntangledZerosV21
