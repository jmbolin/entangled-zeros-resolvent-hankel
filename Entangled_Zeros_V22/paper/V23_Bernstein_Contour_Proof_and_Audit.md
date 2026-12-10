# V23 Non-Circular Exterior Holomorphy, Complete-Circle Envelope, and One-Sided Poisson Aliasing Proof Specification

- Author: Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)
- Date: December 9, 2026
- Status: Frozen Certified-Computation Prototype Specification (pending independent third-party replay and specialist line-by-line review).
- Exact Scope: Certifies the Riemann zeta(s) Hausdorff triple (H_0, H_1, H_upper) at d = 128 in the Shifted Chebyshev basis (R = 1/180, 3600-bit FLINT/Arb), cross-audited across all 257 required moments against 4400-bit power-series Chebyshev moments. Does not extend to Dirichlet L-functions (certified at d = 64 in arb_certify_v22.py) and does not prove all-dimensions positivity.

## 1. Exact Definitions and Complete Singularity Map (Lemma 1.1)
- Completed zeta: xi(s) = (1/2) * s * (s - 1) * pi^(-s/2) * Gamma(s/2) * zeta(s). The poles of Gamma(s/2) at s = -2k (k >= 1) cancel the trivial zeros of zeta(s); s - 1 cancels the simple pole of zeta at s = 1; s cancels the pole of Gamma(s/2) at s = 0. Hence xi(s) is entire of order 1 with all zeros strictly in 0 < Re(s) < 1.
- Squared-coordinate function: F(u) = xi(1/2 + sqrt(u)) is entire of order 1/2 in u, with G(u) = F'(u)/F(u) = (1/2) sum_rho (u + z_rho^2)^(-1) meromorphic on C, holomorphic at u = 0 whenever xi(1/2) != 0, and having simple poles ONLY at u = -z_rho^2.
- Joukowsky map (R = 1/180, c = R/2 = 1/360): z(w) = (R/2)(1 + (w + w^(-1))/2) = (R/4)(w + 1)^2 / w maps |w| = rho_0 > 1 onto Bernstein ellipse E_{rho_0} with semi-axes a(rho_0) = (R/4)(rho_0 + rho_0^(-1)) and b(rho_0) = (R/4)(rho_0 - rho_0^(-1)).
- Exact integrand simplification: (w / z(w)) * (dz / dw) = (w^2 - 1) / (w + 1)^2 = (w - 1) / (w + 1), so f(w) = ((w - 1)/(w + 1)) * G(u_0 - 1/z(w)).
- Complete singularity map on |w| >= rho_0 = 1.4 (including w = infinity):
  - Prefactor (w - 1)/(w + 1) has its only pole at w = -1 (|-1| = 1 < 1.4) and tends to 1 as w -> infinity.
  - z(w) = 0 occurs only at w = -1 (excluded).
  - At w = infinity, u_0 - 1/z(w) -> u_0 = 9/4 (s_0 = 2, where xi(2) != 0), so f is holomorphic at infinity with f(infinity) = b_0.
  - Every finite singularity of f in |w| >= 1.4 corresponds exclusively to a zero rho of xi(s) whose node r_rho = 1 / (9/4 + gamma^2 - delta^2 - 2i*gamma*delta) lies on or outside E_{1.4}.

## 2. Unconditional Exterior Holomorphy Proof Without Assuming RH (Theorem 2.1)
- Part A (Algebraic Critical-Strip Exclusion for |gamma| >= 14): For every zero with |delta| < 1/2 and |gamma| >= 14, A = 9/4 + gamma^2 - delta^2 > 198 and |B| = 2|gamma*delta| < |gamma|, forcing 0 < x = Re(r_rho) < 1/198 and |y| = |Im(r_rho)| = (|B|/A)*x < (14/198)*x (since t/(2 + t^2) is decreasing for t >= sqrt(2)). On this triangle, the convex quadratic psi(x) = ((x - c)/a(1.4))^2 + ((14/198)*x/b(1.4))^2 attains its maximum at the endpoints psi(0) = 4900/5476 = 0.8948137 < 1 and psi(1/198) = 0.7396038 < 1. Hence EVERY critical-strip zero (on-line or off-line) with |gamma| >= 14 lies strictly inside E_{1.4}.
- Part B (Self-Contained Interval Argument Principle for the Entire Completed Function xi(s) on |gamma| <= 14.05):
  - Exact Counting Function and Pole Handling: The Argument Principle is applied to the ENTIRE completed Riemann xi-function xi(s) = (1/2) * s * (s - 1) * pi^(-s/2) * Gamma(s/2) * zeta(s), NOT to raw zeta(s). Because (s - 1) cancels the simple pole of zeta(s) at s = 1, s cancels the pole of Gamma(s/2) at s = 0, and trivial zeros of zeta at -2k (k >= 1) cancel the remaining poles of Gamma(s/2), xi(s) has P = 0 poles inside R = [-0.5, 1.5] x [-14.05, 14.05]. Therefore N_xi(R) = (1/(2*pi*i)) oint (xi'/xi)(s) ds = Z_xi(R) - 0 = Z_zeta(R) = (Z_zeta(R) - P_zeta(R)) + 1.
  - Symmetry Reduction and Direct |xi(s)| Boundary Certification: By xi(1 - s) = xi(s) and xi(bar(s)) = bar(xi(s)), certifying non-vanishing on the quarter-boundary [1.5, 1.5 + 14.05i] U [0.5 + 14.05i, 1.5 + 14.05i] proves xi(s) != 0 on ALL FOUR SIDES of partial R and reduces N_xi(14.05) to (2/pi) * Im(I_vert + I_horiz). Two interval checks execute directly in verify_unconditional_pole_exclusion:
    1. Adaptive Arb outward interval hulls lo.union(hi) across 668 certified arcs directly certify inf |xi(s)| >= 5.1014e-4 (inf |zeta(s)| >= 0.51536) on [1.5, 1.5 + 14.05i] and inf |xi(s)| >= 2.2578e-5 (inf |zeta(s)| >= 0.03404) on [0.5 + 14.05i, 1.5 + 14.05i], proving xi(s) != 0 on all four sides of partial R.
    2. Rigorous complex ball integration (flint.acb.integral) of pure rational xi'(s)/xi(s) = 1/s + 1/(s-1) - (1/2) ln(pi) + (1/2) psi(s/2) + zeta'(s)/zeta(s) (no log branch cut) certifies N_xi(14.05) in [-2.40e-10, +2.40e-10] in 0.56s, uniquely proving the integer zero count N_xi(14.05) = 0 (including xi(1/2) != 0, so G is holomorphic at u = 0).

## 3. Complete-Circle Envelope, Exact Extraction, Aliasing, and 257-Moment Cross-Audit (Proposition 3.1)
- Whole-circle envelope M(1.4): Contiguous shared-endpoint Arb interval hulls lo.union(hi) partition [0, pi] with adaptive bisection terminating only when |f| is finite with ball radius <= 1, certifying M(1.4) <= 1.9378295 across 3,758 exact-hull arcs (max depth 6). Conjugate symmetry |f(bar(w))| = |f(w)| extends the certified upper bound to the entire closed circle |w| = 1.4 with zero rounding gaps.
- Exact Laurent extraction: f(w) = sum_{m>=0} a_m w^(-m) on |w| >= 1.4 (zero positive powers). Cauchy's theorem gives b_tilde_0 = a_0 and b_tilde_k = (1/2) a_k for k >= 1 (the w^(-k) term of T_k integrates to zero).
- Exact one-sided Poisson aliasing bound: |b_tilde_hat_k^(N) - b_tilde_k| <= gamma_k * M(1.4) * 1.4^k * (1.4 / rho)^N / (1 - (1.4 / rho)^N) (gamma_0 = 1, gamma_k = 1/2 for k >= 1), widened directly into every Arb ball before constructing G_d^(0), G_d^(1) via the positive-weight three-term recurrence b_tilde_k^(1) = (R/4)*(b_tilde_{k+1} + 2*b_tilde_k + b_tilde_{|k-1|}), G_d^(upper) = (4/9)*b_tilde_k - b_tilde_k^(1), and interval LDL^T.
- Full 257-moment cross-audit: All 257/257 moments b_tilde_0..b_tilde_256 required by the d = 128 Hausdorff triple achieve 100% interval overlap against independent 4400-bit power-series Chebyshev moments, with max absolute discrepancy <= 7.77714e-661 (1.225s).
