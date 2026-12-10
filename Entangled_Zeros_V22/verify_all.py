"""
verify_all.py
Entangled Zeros V22 — One-Command End-to-End Reproducible Verification Runner

Runs both independent high-precision interval certification pipelines sequentially:
  1. Pure-Python stdlib directed Decimal Euler-Maclaurin certifier for zeta(s)
     (d = 64, 720-digit directed rounding, Hausdorff triple: H_0, H_1, H_upper,
      plus Chebyshev Hankel+Toeplitz certification).
  2. Native 3600-bit (~1080-digit) FLINT/Arb certification suite covering:
     - Full 129-moment cross-audit against the pure-Python Decimal certificate,
     - Exact Chebyshev Minimax Hankel+Toeplitz conditioning benchmark (d = 1..64),
     - Complete GRH Hausdorff triple certification at d = 64 for 10 completed L-functions
       (Riemann zeta + 9 primitive Dirichlet L-functions across q in {3,4,5,7,8,12}),
     - Synthetic Landau-Siegel zero detection audit (proving H_0, H_1 blindness vs H_upper),
     - Extended d = 64 synthetic complex off-line quartet detection-horizon audit.
"""

import subprocess
import sys
import time
from pathlib import Path


def main() -> None:
    root = Path(__file__).resolve().parent
    t0 = time.time()

    dec_out = root / "experiments" / "decimal_certificate_v22_d64.json"
    dec_out.parent.mkdir(parents=True, exist_ok=True)

    print("=== STEP 1/2: PURE-PYTHON DIRECTED DECIMAL HAUSDORFF CERTIFIER (d=64, 720 DIGITS, ZERO EXTERNAL DEPS) ===")
    r1 = subprocess.run(
        [
            sys.executable,
            str(root / "verification" / "decimal_certify_v22.py"),
            "--dimension", "64",
            "--digits", "720",
            "--N", "512",
            "--M", "300",
            "--out", str(dec_out),
        ],
        cwd=str(root),
    )
    if r1.returncode != 0:
        raise SystemExit(r1.returncode)

    print("\n=== STEP 2/2: NATIVE 3600-BIT FLINT/ARB V22 SUITE (d=64, CHEBYSHEV, 10 L-FUNCTIONS, SIEGEL AUDIT) ===")
    r2 = subprocess.run(
        [sys.executable, str(root / "verification" / "arb" / "arb_certify_v22.py")],
        cwd=str(root),
    )
    if r2.returncode != 0:
        raise SystemExit(r2.returncode)

    print(f"\nALL V22 CERTIFICATES VERIFIED END-TO-END IN {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
