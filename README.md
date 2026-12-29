# Entangled Zeros — Resolvent-Hankel Operators and Interval Certification Suite (V21.1, V22.1, V23)

- **Author:** Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)
- **Scope:** Author-audited operator theory, lightweight Lean 4 scalar algebraic companions, and outward-rounded interval-arithmetic certification pipelines (pure-Python directed `Decimal` + native `python-flint` / Arb ball arithmetic).
- **Important Scope Notice:** No finite-dimensional certificate in this repository claims to prove the Riemann Hypothesis (RH) or Generalized Riemann Hypothesis (GRH). All claims are strictly separated into five verification tiers in `MASTER_CLAIM_LEDGER.md`.

## Repository Layout

- `MASTER_CLAIM_LEDGER.md` — Five-tier verification ledger separating author-written analytic proofs, Lean 4 scalar checks, interval-certified computations, numerical benchmarks, and open problems.
- `EXTERNAL_REVIEW_AND_REPLAY_GUIDE.md` — Clean-environment replay checklist and theorem-by-theorem specialist review guide.
- `Entangled_Zeros_V21/` — **V21.1 (Paper IV):** Direct trace-class Hankel operator `H_ell` on `l^2(N_0)`, Lagrange-monomial finite-isolation negative spectral index theorem, dual `d = 32` Riemann zeta certificates (420-digit Decimal + 1500-bit FLINT/Arb), and `EntangledZerosV21.lean`.
- `Entangled_Zeros_V22/` — **V22.1 & V23 Unified Preprint:**
  - `paper/Entangled_Zeros_V23_Unified.pdf` (`.tex`) — Self-contained unified preprint consolidating V22.1 and V23 (inlined Lagrange-monomial finite isolation and negative spectral index proof, genus-0 Hadamard exponential-factor cancellation, all-dimensions Hausdorff triple GRH equivalence, Landau-Siegel separation, Chebyshev conditioning audit, non-circular Bernstein-ellipse exterior holomorphy proof with explicit `0 <= k < N` Poisson aliasing bound, `d = 64` across 10 completed L-functions, and `d = 128` Riemann zeta Hausdorff triple).
  - `paper/Entangled_Zeros_V22.pdf` (`.tex`) — Standalone V22.1 release (`d = 64` certification across 10 completed L-functions, `q in {1,3,4,5,7,8,12}`).
  - `paper/V23_Bernstein_Contour_Proof_and_Audit.pdf` (`.tex`, `.md`) — Standalone V23 technical note for non-circular exterior holomorphy on `|w| >= 1.4` at `R = 1/180`, whole-circle `lo.union(hi)` envelope `M(1.4)`, 257/257-moment cross-audit against 4400-bit power series, and Riemann zeta Hausdorff triple `(H_0, H_1, H_upper)` at `d = 128`.
  - `verification/lean/EntangledZerosV22.lean` — Lightweight Lean 4 scalar algebraic sanity helper (not part of the main verification claims, which rest on analytic proofs plus dual FLINT/Arb and Decimal interval certificates).

## Clean-Environment Replay

```bash
pip install -r Entangled_Zeros_V22/requirements.txt

# 1. V21.1 dual d = 32 Riemann zeta suite
python Entangled_Zeros_V21/verify_all.py

# 2. V22.1 dual d = 64 suite (10 completed L-functions)
python Entangled_Zeros_V22/verify_all.py

# 3. V23 non-circular direct Bernstein-ellipse d = 128 Riemann zeta triple
python Entangled_Zeros_V22/experiments/v23_bernstein_chebyshev_prototype.py
```

All three suites run automatically on every push on clean Ubuntu Linux Python 3.12 via `.github/workflows/ci.yml`.
