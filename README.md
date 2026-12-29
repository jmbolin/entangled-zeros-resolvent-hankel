# Entangled Zeros — Resolvent-Hankel Operators and Interval Certification Suite (V21.1, V22.1, V23)

- **Author:** Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)
- **Scope:** Author-audited operator theory, lightweight Lean 4 scalar algebraic companions, and outward-rounded interval-arithmetic certification pipelines (pure-Python directed `Decimal` + native `python-flint` / Arb ball arithmetic).
- **Important Scope Notice:** No finite-dimensional certificate in this repository claims to prove the Riemann Hypothesis (RH) or Generalized Riemann Hypothesis (GRH). All claims are strictly separated into five verification tiers in `MASTER_CLAIM_LEDGER.md`.

## Repository Layout

- `MASTER_CLAIM_LEDGER.md` — Five-tier verification ledger separating author-written analytic proofs, Lean 4 scalar checks, interval-certified computations, numerical benchmarks, and open problems.
- `EXTERNAL_REVIEW_AND_REPLAY_GUIDE.md` — Clean-environment replay checklist and theorem-by-theorem specialist review guide.
- `Entangled_Zeros_V21/` — **V21.1 (Paper IV):** Direct trace-class Hankel operator `H_ell` on `l^2(N_0)`, Lagrange-monomial finite-isolation negative spectral index theorem, dual `d = 32` Riemann zeta certificates (420-digit Decimal + 1500-bit FLINT/Arb), and `EntangledZerosV21.lean`.
- `Entangled_Zeros_V22/` — **V22.1, V23, and V24 Unified Preprint:**
  - `paper/Entangled_Zeros_V24_Unified.pdf` (`.tex`) — Flagship V24 Unified manuscript introducing the single-operator Unified Upper-Boundary Spectral Inertia Theorem (`ind_-(U_chi) = N_C + N_R`, sharp trace bound `||U_chi||_1 <= (4*sqrt(2)/9) b_0(chi)`, single-operator GRH equivalence `GRH_chi <=> U_chi >= 0`, monotonic finite-compression convergence), gapped-monomial vs shifted-Chebyshev separation constants, classical Grommer/Conrey/Schmudgen/Trefethen lineage, 600-bit mixed-inertia verification (`experiments/v24_unified_inertia_verify.py`), and complete non-circular direct Bernstein-ellipse `d = 128` Hausdorff triple certification across **all 10 completed L-functions** (`experiments/v23_dirichlet_bernstein_d128.py` + `v23_bernstein_chebyshev_prototype.py`, 30 matrices, 2,570 cross-audited moments).
  - `paper/Entangled_Zeros_V23_Unified.pdf` (`.tex`) — Prior V23 Unified preprint (`d = 64` across 10 L-functions + `d = 128` zeta triple).
  - `paper/Entangled_Zeros_V22.pdf` (`.tex`) — Standalone V22.1 release (`d = 64` across 10 L-functions).
  - `paper/V23_Bernstein_Contour_Proof_and_Audit.pdf` (`.tex`, `.md`) — Standalone V23 technical note for non-circular exterior holomorphy on `|w| >= 1.4` at `R = 1/180`.
  - `verification/lean/EntangledZerosV22.lean` — Lightweight Lean 4 scalar algebraic sanity helper (not part of the main verification claims).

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
