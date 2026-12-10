# ENTANGLED ZEROS IV: ARITHMETIC HANKEL OPERATORS, NEGATIVE SPECTRAL INDEX, AND OBSTRUCTIONS TO WEIL POSITIVITY (V21 CONSOLIDATION EDITION)

* Author: Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)
* Affiliation: JBOSI LLC, Independent Research Division, Stuart and Juno Beach, Florida
* Document ID: JB-COS-ENTANGLED-ZEROS-PAPER-IV-2026-V21
* Timestamp: 2026-11-27 15:35:00 EST
* Format Standard: UTF-8 Plain-Text Markdown (.md), Native 1,200-Character Semantic RAG Format
* Verification Artifacts:
  * LaTeX Master Source: `paper/Entangled_Zeros_IV.tex`
  * Directed Decimal Euler-Maclaurin Interval Engine (420/480 digits): `verification/decimal_certify.py` & `experiments/decimal_certificate_32.json`
  * Native FLINT/Arb 1500-Bit (~451-digit) Complex Ball Engine (`python-flint 0.9.0`): `verification/arb/arb_certify_v21.py` & `verification/certificates/flint_arb_certificate_32.json`
  * Lean 4 Structural & Algebraic Deductions: `verification/lean/EntangledZerosV21.lean` & `MATHEMATICAL_STATUS.md`

## Abstract

We consolidate and reduce the arithmetic core of the Entangled Zeros research program. Taylor coefficients `b_k` of the logarithmic derivative `G(u) = F'(u)/F(u)` of the completed Riemann zeta function `F(u) = xi(1/2 + sqrt(u)) / xi(1/2)` at the squared centered coordinate `u_0 = 9/4` (`s_0 = 2`) define a family of real Hankel matrices `M_N^(ell) = (b_(i+j+ell))_(i,j=0)^N` (`ell >= 0`) directly from prime powers, the digamma function, and elementary rational terms without precomputed zeta zeros. Using the unconditional critical-strip geometry `0 < Re(r_rho)` and `|r_rho| < 1/2` (`|r_rho| <= sqrt(9/8) Re(r_rho)`), a direct rank-one transpose expansion `H_ell = sum_(gamma > 0) m_rho r_rho^(ell+1) v(r_rho) v(r_rho)^T` defines an unconditionally trace-class, real self-adjoint operator on ordinary sequence space `l^2(N_0)` satisfying `||H_ell||_1 <= 2^(-ell) sqrt(2) b_0` (`||H_0||_1 <= 0.032558134`, `||H_1||_1 <= 0.016279067`) without assuming the Riemann Hypothesis. For every integer shift `ell >= 0`, we give an elementary Lagrange-monomial polynomial isolation proof that the negative spectral index `n_-(H_ell)` equals the exact number of distinct nonreal conjugate node pairs `{r_rho, conj(r_rho)}` (equivalently, the number of distinct off-line zero quartets of `xi(s)`), so that `RH <=> n_-(H_ell) = 0 <=> H_ell >= 0 <=> M_N^(ell) >= 0` for all `N >= 0`. We correct the unconditional trace bound of the weighted Sobolev theta-quotient operator `C_Y` on `Y = X / N_theta` (`||C_Y||_1 <= 13 sqrt(9/8) b_0 <= 0.317441805`, withdrawing the V19 signed-moment identification), prove that the V20 Laplace-Erlang bridge `E_N^* C_Y E_N = 2 M_N^(1)` is an exact even-sector quadratic-form pullback (paired with the odd-derivative pullback `q(e_i', e_j') = 2(b_(i+j) - (9/4) b_(i+j+1))` for `i, j >= 1`), distinguish atomic measure weights from Hilbert-space eigenvector multiplicities, and establish both the endpoint-difference jump-kernel no-go theorem on `phi * v` and the `O(gamma^(-10))` quantitative finite-detection obstruction theorem. Two independent interval-arithmetic implementations — 420/480-digit directed Python Decimal with exact rational Bernoulli numbers and analytic Euler-Maclaurin remainder bounds, and 1500-bit (~451-digit) native FLINT/Arb complex ball series — cross-certify `b_0, ..., b_63` (with `100%` interval overlap and `2.576e-242` maximum relative difference) and certify all `32 / 32` positive `LDL^T` Cholesky pivots for both `M_N^(0)` and `M_N^(1)`. Synthetic off-line quartet experiments across 8 heights (`gamma in [3, 3*10^12 + 1]`) and 3 displacements (`delta in {0.25, 10^(-3), 10^(-6)}`) confirm detection at low heights (`gamma <= 14.134725`) and masking `> 32` at high heights (`gamma >= 100`), verifying the theoretical obstruction. The remaining open arithmetic positivity inequality on `D(C_c^infinity(R))` (`D = d^2/dx^2 - 1/4`) is isolated explicitly.

## 1. Scope and Relation to Prior Work

The V1–V13 phase of Entangled Zeros embedded Hardy's function `Z(t)` into a covariant Japanese-bracket Sturm-Liouville potential and analyzed multi-well WKB localization, reflection symmetry, and heat-trace extrapolation. While those constructions yield useful semiclassical mathematical-physics benchmarks (archived separately in `companion_physics/`), functional-equation reflection symmetry `xi(s) = xi(1 - s)` and Sturm-Liouville self-adjointness cannot by themselves exclude reflection-symmetric off-line zero quartets. Rounds V14 and V18–V20 introduced pure-arithmetic moments at `s = 2`, the theta-translation null radical `N_theta`, the weighted Sobolev quotient `Y = X / N_theta`, and the Laplace-Erlang bridge. In this V21 Consolidation Edition, we strip away all quantum-information, modular, Krein PT-symmetry, and hardware overlays, place the direct infinite Hankel operator `H_ell` on `l^2(N_0)` at the foundation, and replace overstated operator-isomorphism and signed-trace claims with exact, unconditional theorems.

Our moment formulation belongs to the classical tradition of real-zero criteria and Hamburger/Stieltjes moment problems, alongside Bombieri and Lagarias's explicit-formula analysis of Li's criterion, Connes and Consani's archimedean Weil positivity study, and especially Masatoshi Suzuki's screw-function Hankel criteria and Weil-distribution Hilbert spaces. We make no claim of priority for Hadamard factorization, the Guinand-Weil explicit formula, or the existence of RH-equivalent Hankel matrices. Our specific technical contributions are:
1. The unconditional trace-class construction `H_ell` on `l^2(N_0)` at `u_0 = 9/4` (`s_0 = 2`) with explicit trace-norm bound `||H_ell||_1 <= 2^(-ell) sqrt(2) b_0` (Theorem 3.1).
2. The elementary Lagrange-monomial polynomial isolation proof that `n_-(H_ell)` counts distinct off-line zero quartets across all shifts `ell >= 0` (Lemma 4.1 & Theorem 4.2).
3. The corrected unconditional trace norm bound `||C_Y||_1 <= 13 sqrt(9/8) b_0 < 0.318` on `Y = X / N_theta`, the parity decomposition `n_-(C_Y) = 2 n_-(H_0)`, and the exact even-sector (`E_N^* C_Y E_N = 2 M_N^(1)`) and odd-derivative (`2(b_(i+j) - (9/4) b_(i+j+1))`) Laplace-Erlang pullback identities (Proposition 6.1 & Theorem 7.1).
4. The endpoint-difference jump-kernel no-go theorem on `phi * v` (Theorem 8.2) and the `O(gamma^(-10))` quantitative finite-detection limitation theorem (Theorem 9.1).
5. Dual 32-dimensional interval certificates (420/480-digit directed Decimal Euler-Maclaurin and 1500-bit FLINT/Arb complex ball series) and an `8 x 3` synthetic quartet detection-horizon benchmark (Section 10).

## 2. Arithmetic Moment Construction at `s_0 = 2` (`u_0 = 9/4`) and Strip Geometry

Let `xi(s) = (1/2) s (s - 1) pi^(-s/2) Gamma(s/2) zeta(s)`, `F(u) = xi(1/2 + sqrt(u)) / xi(1/2)`, and `G(u) = F'(u) / F(u)`. By `xi(s) = xi(1 - s)`, `F(u)` is entire of order `1/2` with `F(0) = 1`. Indexing distinct upper-half-plane zeros `rho = 1/2 + delta + i*gamma` (`gamma > 0`, `|delta| < 1/2`) with analytic multiplicities `m_rho >= 1` and setting `z_rho = gamma - i*delta`, Hadamard factorization yields:
`F(u) = prod_(gamma > 0) (1 + u / z_rho^2)^(m_rho)` and `G(u) = sum_(gamma > 0) m_rho / (u + z_rho^2)`.
At `u_0 = 9/4` (`s_0 = 1/2 + sqrt(9/4) = 2`), define the transformed zero nodes and Taylor moments:
`r_rho := (9/4 + z_rho^2)^(-1)` and `b_k := ((-1)^k / k!) G^((k))(9/4) = sum_(gamma > 0) m_rho r_rho^(k + 1)`.
In the neighborhood of `u_0 = 9/4` (`Re(s) > 1`), logarithmic differentiation gives the zero-free arithmetic formula:
`G(u) = (1 / (2 * sqrt(u))) * [ 1/s + 1/(s - 1) - (1/2) ln(pi) + (1/2) psi(s/2) - sum_(n >= 2) Lambda(n) / n^s ]`.

* **Lemma 2.1 (Strip Geometry — Algebraic Check: EntangledZerosV21.lean 21.1):**
  Every transformed node `r_rho` (`gamma > 0`, `|delta| < 1/2`) satisfies `0 < Re(r_rho)`, `|r_rho| < 1/2`, and `|r_rho| <= sqrt(9/8) Re(r_rho)`. Moreover, `r_rho in R <=> Im(r_rho) = 0 <=> delta = 0`.
  * *Proof:* Write `r_rho = (A - i*B)^(-1)` with `A = 9/4 + gamma^2 - delta^2 > 2 + gamma^2 > 2` and `B = 2*gamma*delta` (`|B| < gamma`). Then `Re(r_rho) = A / (A^2 + B^2) > 0`, `|r_rho| < 1/2`, and `|r_rho|^2 / (Re r_rho)^2 = 1 + B^2 / A^2 <= 1 + gamma^2 / (2 + gamma^2)^2 <= 9/8` since `(gamma^2 - 2)^2 >= 0`. Finally, `Im(r_rho) = B / (A^2 + B^2) = 0 <=> 2*gamma*delta = 0 <=> delta = 0`.

## 3. Direct Unconditional Trace-Class Hankel Operator `H_ell` on `l^2(N_0)`

* **Theorem 3.1 (Unconditional Trace-Class Construction — Classical Proof; Scalar Bound Check: 21.2):**
  For every integer shift `ell >= 0`, the infinite Hankel matrix `H_ell = (b_(i+j+ell))_(i,j >= 0)` defines a trace-class self-adjoint operator on `l^2(N_0)` via the absolutely convergent rank-one transpose series:
  `H_ell = sum_(gamma > 0) m_rho r_rho^(ell + 1) v(r_rho) v(r_rho)^T` (`v(r) = (1, r, r^2, ...)^T`),
  satisfying the unconditional trace-norm bound:
  `||H_ell||_1 <= sum_(gamma > 0) (m_rho |r_rho|^(ell + 1)) / (1 - |r_rho|^2) <= 2^(-ell) * sqrt(2) * b_0`.
  * *Certified Unconditional Bounds (1500-Bit FLINT/Arb):* Using `b_0 in [0.023022077176666892, 0.023022077176666893]`, we have `||H_0||_1 <= 0.032558134` and `||H_1||_1 <= 0.016279067` with zero RH assumption.

## 4. Exact Negative Spectral Index via Lagrange-Monomial Polynomial Isolation

* **Lemma 4.1 (Finite Lagrange-Monomial Node Isolation):**
  For any finite conjugation-invariant subset `E` of the bounded node set `S = {r_rho}` (which accumulates only at `0`) and any conjugation-symmetric target values `{a_r}_(r in E)`, choosing `0 < eta < min_(r in E) |r|` and letting `L_r(t)` be the Lagrange interpolation polynomials on the finite set `S_0 = {r in S : |r| >= eta}`, the real-coefficient polynomials `p_n(t) = sum_(r in E) a_r L_r(t) (t / r)^n` satisfy `p_n(r) = a_r` on `E`, `p_n(r) = 0` on `S_0 \ E`, and `sum_(r notin E) m(r) |r| |p_n(r)|^2 -> 0` geometrically as `n -> infinity`.
* **Theorem 4.2 (Direct Negative-Index Theorem — Classical Proof; Scalar Sign Check: 21.3):**
  For every shift `ell >= 0`, the negative spectral index `n_-(H_ell)` equals the number of distinct nonreal conjugate node pairs `{r_rho, conj(r_rho)}` in `Im(rho) > 0` (equivalently, the number of distinct off-line zero quartets of `xi(s)`). In particular:
  `RH <=> n_-(H_ell) = 0 <=> H_ell >= 0 <=> M_N^(ell) >= 0` for all `N >= 0`.

## 5. Stieltjes Representation and Multiplicity Distinction

Under RH, `G(u) = integral_0^infinity (u + t)^(-1) d(mu)(t)` with `mu = sum_(gamma > 0) m_rho delta_(gamma^2) >= 0`, and `Im G(u) <= 0` for `Im(u) > 0`. On the scalar moment Hilbert space `L^2(nu)` (`nu = sum m_rho r_rho delta_(r_rho)`), the multiplication operator `(T p)(t) = t p(t)` is bounded, positive, and injective (`||T|| <= 1/2`), and `H_EZ = sqrt(T^(-1) - (9/4)I)` has eigenvalues equal to the distinct positive zero ordinates `gamma_rho`. As noted in V21 Issue C, in a scalar atomic `L^2(nu)` space an analytic multiplicity `m_rho >= 2` increases the atom's weight `m_rho r_rho` rather than creating `m_rho` orthogonal eigenvectors; reproducing multiplicity-counted determinants requires an explicit direct-sum fiber space `direct_sum_rho C^(m_rho)`.

## 6. Theta Quotient `Y = X / N_theta` and Corrected Unconditional Trace Bound

On the weighted Sobolev space `X = { f in H_loc^1(R) : integral e^(2|x|)(|f|^2 + |f'|^2) dx < infinity }`, the Guinand-Weil form `q(f, g) = sum_w m(w) conj(L_(-conj(w))(f)) L_w(g)` (`w = rho - 1/2`) annihilates the closed theta-translation subspace `N_theta = closure_X(span{phi(. - h) : h in R})` and descends to a trace-class self-adjoint operator `C_Y` on `Y = X / N_theta`.
* **Proposition 6.1 (Corrected Unconditional Trace Norm Bound — Classical Proof; Scalar Check: 21.4):**
  Because `min(1, |w|^(-2)) <= (13/4) |r_rho|` across all `t = |w|^2 >= 0`, `C_Y` satisfies the unconditional trace-norm bound:
  `||C_Y||_1 <= 13 * sqrt(9/8) * b_0 <= 0.317441805 < 0.318`.
  (This replaces the withdrawn V19 identification of `sum 2 m(w) |w|^(-2)` with `-2 Xi''(0)/Xi(0) = 0.09241997`, which differs from the absolute sum by `2 delta^2 / (gamma^2 + delta^2)^2 > 0` at off-line zeros.) Under parity reflection `J f(x) = f(-x)`, the even and odd sectors of `Y` each have negative index `n_-(H_0)`, so `n_-(C_Y) = 2 n_-(H_0)`.

## 7. Laplace-Erlang Even-Sector Pullback (Not Unitary Equivalence)

At decay rate `a = 3/2` (`u_0 = a^2 = 9/4`), the real-even exponential kernel `k_a(x) = (1/3) e^(-3|x|/2) in X` has bilateral Laplace transform `L_w(k_a) = (9/4 - w^2)^(-1) = r_rho`, and its `(j + 1)`-fold convolution powers `e_j = k_a^{*(j+1)} in X` satisfy `L_w(e_j) = r_rho^(j + 1)`.
* **Theorem 7.1 (Exact Even-Sector and Odd-Derivative Form Pullbacks — Classical Proof; Algebraic Check: 21.5):**
  For all `i, j >= 0`, `q(e_i, e_j) = <[e_i], C_Y [e_j]>_Y = 2 b_(i+j+1)`, so the finite map `E_N c = sum_(j=0)^N c_j [e_j]` satisfies the exact quadratic-form pullback `E_N^* C_Y E_N = 2 M_N^(1)`. For `i, j >= 1`, the odd weak derivatives `e_i', e_j' in X` satisfy `q(e_i', e_j') = 2(b_(i+j) - (9/4) b_(i+j+1))`.

## 8. Unconstrained Pole Elimination `D = d^2/dx^2 - 1/4` and Endpoint-Difference No-Go Theorem

* **Proposition 8.1 (Hyperbolic Pole Elimination & Differential Annihilator `D = d^2/dx^2 - 1/4`):**
  Every `f in X` has its pole moments `M_+- (f) = integral e^(+-x/2) f(x) dx` eliminated without altering `Q(f)` by subtracting a linear combination of `phi(. - h)` and `phi(. + h)` (`det_M(h) = sinh(h)/2 > 0`), and on `C_c^infinity(R)` the pole-free subspace equals `D(C_c^infinity(R))` where `D = d^2/dx^2 - 1/4`.
* **Theorem 8.2 (Endpoint-Difference Jump-Kernel No-Go Theorem):**
  There is no nonnegative Borel measure `nu >= 0` on `R^2` such that `Q(phi * v) = integral |v(x) - v(y)|^2 d(nu)(x,y)` for all compact smooth `v` (null-translate annihilation forces `nu` onto the diagonal `x = y`, contradicting narrow-bump archimedean positivity `Q(f) >= [c + (1/2) ln(1/(8*eps))] ||f||_2^2 > 0` for `eps < ln 2`).

## 9. Quantitative Limits of Finite-Dimensional Quartet Detection

* **Theorem 9.1 (High-Ordinate Quartet Masking — Classical Proof; Rayleigh Bound Check: 21.6):**
  Multiplying `xi(s)` by a reflection-symmetric quartet polynomial with zeros `1/2 +- delta +- i*gamma` (`0 < |delta| < 1/2`) perturbs `H_0` by `||Delta H_0||_1 <= 2|r|/(1 - |r|^2) = O(gamma^(-2))`, while the isolated `2 x 2` pair determinant scales as `-4 v^2 (u^2 + v^2) ~ -16 delta^2 / gamma^10`. Consequently, for any fixed positive-definite section `M_N^(0)`, all synthetic quartets with sufficiently large ordinate `gamma` preserve strict positive definiteness of `M_N^(0)`.

## 10. Dual Dimension-32 Interval Certificates and Synthetic Detection-Horizon Audit

Both the 420/480-digit directed Python Decimal Euler-Maclaurin engine (`verification/decimal_certify.py`) and the 1500-bit (~451-digit) native FLINT/Arb complex ball series engine (`verification/arb/arb_certify_v21.py`) independently certify all 64 moments `b_0, ..., b_63` (with `100%` interval overlap and `2.576e-242` maximum relative difference) and certify all `32 / 32` positive `LDL^T` pivots of `S_(i,j) = 200^(i+j) b_(i+j+ell) / b_ell` for both `ell = 0` and `ell = 1`:
* Dimension `d = 1`: Unshifted pivot `>= 9.999999999e-01` | Shifted pivot `>= 9.999999999e-01`
* Dimension `d = 4`: Unshifted pivot `>= 1.433051566e-04` | Shifted pivot `>= 4.917177483e-05`
* Dimension `d = 8`: Unshifted pivot `>= 2.535982284e-13` | Shifted pivot `>= 4.394145138e-14`
* Dimension `d = 16`: Unshifted pivot `>= 2.660338278e-36` | Shifted pivot `>= 1.928790526e-37`
* Dimension `d = 24`: Unshifted pivot `>= 5.350064958e-64` | Shifted pivot `>= 2.520713555e-65`
* Dimension `d = 32`: Unshifted pivot `>= 1.682140892e-94` | Shifted pivot `>= 5.025388108e-96`

### Synthetic Off-Line Quartet Detection-Horizon Audit (`d = 1..32`)

First negative `LDL^T` pivot dimension (or `> 32` when masked through dimension 32) for synthetic off-line quartets `1/2 +- delta +- i*gamma`:
* `gamma = 3`: fails at `d = 3` (`delta = 0.25`), `d = 4` (`delta = 10^(-3)`), `d = 6` (`delta = 10^(-6)`).
* `gamma = 6`: fails at `d = 3` (`delta = 0.25`), `d = 5` (`delta = 10^(-3)`), `d = 7` (`delta = 10^(-6)`).
* `gamma = 10`: fails at `d = 4` (`delta = 0.25`), `d = 7` (`delta = 10^(-3)`), `d = 9` (`delta = 10^(-6)`).
* `gamma = 14.134725`: fails at `d = 4` (`delta = 0.25`), `d = 7` (`delta = 10^(-3)`), `d = 10` (`delta = 10^(-6)`).
* `gamma in {100, 1000, 10^6, 3000000000001}`: `> 32` across all three displacements (`delta in {0.25, 10^(-3), 10^(-6)}`), confirming Theorem 9.1.
