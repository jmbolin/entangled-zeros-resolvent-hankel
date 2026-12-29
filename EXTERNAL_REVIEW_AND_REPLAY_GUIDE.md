# EXTERNAL SPECIALIST REVIEW AND CLEAN-ENVIRONMENT REPLAY GUIDE

- Author: Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)
- Date: December 29, 2026 (v1.1.0 Audited Release Package)
- Status: Clean Ubuntu Python 3.12 CI Verified on Both GitHub Repositories (Physics CI Run 52604245312 PASS 32s; Math V21/V22/V23 CI Run 52600722856 PASS 19s/1m49s/1m43s); Independent Specialist Review Pending
- Policy: New speculative extensions (d = 256, GL(2) automorphic L-functions) remain PAUSED until the existing flagship preprints and certificates receive independent theorem-level specialist review.

---

## 1. Clean-Environment Third-Party Replay Commands (From Frozen ZIP Archives)

Any independent analyst can replay all certificates in a fresh Python 3.12 environment (Linux, macOS, Windows, or Docker) with zero precomputed zero tables:

### A. Standalone Mathematical Physics Bundle (`Zenodo_Release_Bundles_2026-12-29/Bolin_2026_Confinement_Tilted_Multiplicity_Scaling_v1.1.0_Bundle.zip` / GitHub `jmbolin/confinement-tilted-multiplicity-scaling` v1.1.0)
- Unzip archive into a fresh empty directory.
- Install dependencies: `pip install -r Confinement_Tilted_Multiplicity_Physics/requirements.txt` (`numpy >= 1.26.0`, `scipy >= 1.12.0`, `matplotlib >= 3.8.0`).
- Execute: `python Confinement_Tilted_Multiplicity_Physics/verify_physics.py` (~0.16 seconds) and `python Confinement_Tilted_Multiplicity_Physics/generate_figures.py`.
- Check `results/physics_verification_results.json` for `all_assertions_passed: true` (including Benchmark 1B nonzero `sigma = 0.4`, `E_2/E_0` cubic softening, and 40-decade Herring tunneling across `lambda = 8..60`) and compare SHA-256 hashes against `Confinement_Tilted_Multiplicity_Physics_SHA256_MANIFEST.json`.

### B. Entangled Zeros V22.1 (d = 64, 10 L-Functions) & V23 Unified (d = 128 Zeta + 9 Dirichlet L-Functions) (`Zenodo_Release_Bundles_2026-12-29/Bolin_2026_Entangled_Zeros_V22p1_V23_Unified_v1.1.0_Bundle.zip` / GitHub `jmbolin/entangled-zeros-resolvent-hankel` v1.1.0)
- Unzip archive into a fresh empty directory.
- Install FLINT/Arb binding: `pip install -r Entangled_Zeros_V22/requirements.txt` (`python-flint >= 0.9.0`; note `decimal_certify_v22.py` uses Python 3 standard library only).
- Replay V22.1 dual `d = 64` pipeline (~3 minutes total): `python Entangled_Zeros_V22/verify_all.py`.
- Replay V23 non-circular `d = 128` Riemann zeta Hausdorff triple (~2 minutes total): `python Entangled_Zeros_V22/experiments/v23_bernstein_chebyshev_prototype.py`.
- Replay V23 non-circular `d = 128` 9-character primitive Dirichlet L-function suite (~45 minutes on 9 workers): `python Entangled_Zeros_V22/experiments/v23_dirichlet_bernstein_d128.py` (verifying `dirichlet_L_functions_certified == 9` and `all_assertions_passed == true` in `experiments/v23_dirichlet_d128_results.json`).
- Verify in `experiments/v23_bernstein_prototype_results.json`:
  1. `unconditional_pole_exclusion_certificate.counting_function` explicitly names entire `xi(s)` (`P = 0` poles).
  2. `part_b_boundary_min_abs_xi_vert_lower > 0`, `part_b_boundary_min_abs_xi_horiz_lower > 0`, and `part_b_unique_integer_zero_count_N_xi == 0`.
  3. `inner_ellipse_envelope_M_rho0_1p4_R180_upper` finite and strictly positive over `lo.union(hi)` arcs.
  4. `cross_audit_all_257_moments_vs_4400bit_power_series.all_257_overlap == true`.
  5. `zeta_d128_hausdorff_triple_R180`: `H0_certified_d128`, `H1_certified_d128`, `H_upper_certified_d128` all `true`, and `all_assertions_passed == true`.

---

## 2. Targeted Specialist Theorem-Level Review Checklist (Priority Order)

Reviewers should inspect the actual `.tex` proofs and Python source directly — NOT portfolio summaries:

1. **V23 Non-Circular Pole Exclusion & Aliasing (`V23_Bernstein_Contour_Proof_and_Audit.tex` + `v23_bernstein_chebyshev_prototype.py`):**
   - Check Lemma 1.1 singularity map (`f(w) = ((w - 1)/(w + 1)) G(u_0 - 1/z(w))`, `w = -1`, `u = 0`, `w = infinity`).
   - Check Theorem 2.1 Part A (convex-triangle exclusion `((x - c)/a)^2 + ((14/198) x / b)^2 < 1` for all `|gamma| >= 14, |delta| < 1/2`) and Part B (Argument Principle applied to ENTIRE `xi(s)` with `P = 0`, symmetry reduction, `inf |xi(s)| > 0` on 668 exact-hull arcs, pure-rational `zeta'/zeta` ball integral `N_xi(14.05) = 0`).
   - Check Proposition 3.1 whole-circle `lo.union(hi)` envelope `M(1.4)`, Laurent `1/2` normalization for `k >= 1`, one-sided Poisson aliasing bound, positive-weight three-term Chebyshev recurrence for `H_1` and `H_upper`, and interval `LDL^T` propagation.
2. **Standalone Mathematical Physics (`Confinement_Tilted_Multiplicity_Scaling.tex`):**
   - Check Proposition 1.2 (Friedrichs domain and Rellich-Kondrachov compact resolvent).
   - Check Theorem 3.1 (IMS cutoff `R_lambda = lambda_eff^(-1/(4m))`, local well-indexing vs global spectrum, exact `O(x_*)` drift coefficient `C_drift`, and uniformity of the `O(lambda_eff^(-beta_2(m)))` remainder under Assumptions H1–H3).
   - Check Theorem 4.1 (general-parameter `m = 2` reduction to `K(kappa, eta)` with `kappa = |c_2|^(-4/3)` and `eta = gamma_0 sqrt(lambda w(0)) / |c_2|`, norm-resolvent error `O(lambda^(-1/2))`, and `kappa`-invariant Rayleigh-Schrodinger cubic-softening expansion).
   - Check Theorem 5.1 (separation of proved weighted `H^1` Agmon upper bound from Helffer-Sjostrand symmetric double-well splitting).
3. **Entangled Zeros V21.1 (`Entangled_Zeros_IV.tex`):**
   - Check Theorem 3.1 (conjugate-paired real-symmetric rank-one trace-class convergence on complex `l^2(N_0)`).
   - Check Lemma 4.1 & Theorem 4.2 (Lagrange-monomial finite isolation on `S_0 = {|r| >= eta}`, exponential tail decay, and multiplicity invariance of `n_-(H_ell)`).
4. **Entangled Zeros V22.1 (`Entangled_Zeros_V22.tex`):**
   - Check Lemma 2.1 (genus-0 Hadamard product canceling `e^(B s)` for real primitive characters and complex conjugate pairs).
   - Check Theorem 3.1 & Corollary 3.2 (all-dimensions Hausdorff equivalence, `supp(nu) subset [0, 1]`, non-canceling residues `-m_pair / u_0 != 0`, and explicit non-asymptotic Landau-Siegel thresholds).
