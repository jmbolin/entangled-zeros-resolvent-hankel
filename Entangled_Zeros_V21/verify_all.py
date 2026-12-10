"""
verify_all.py
Single-command end-to-end reproducibility runner for Entangled Zeros V21.1.

Runs:
  1. Zero-dependency 420-digit directed Python Decimal Euler-Maclaurin certification
     (verification/decimal_certify.py -> experiments/decimal_certificate_32.json).
  2. Native 1500-bit (~451-digit) FLINT/Arb complex ball power-series cross-certification,
     100% interval-overlap audit, synthetic quartet detection-horizon grid, and d=16
     multi-scale resolvent scan (verification/arb/arb_certify_v21.py ->
     verification/certificates/flint_arb_certificate_32.json).
"""

import subprocess
import sys
import time
from pathlib import Path


def main():
    t0 = time.time()
    repo = Path(__file__).resolve().parent
    dec_script = repo / "verification" / "decimal_certify.py"
    dec_out = repo / "experiments" / "decimal_certificate_32.json"
    arb_script = repo / "verification" / "arb" / "arb_certify_v21.py"

    print("=== STEP 1/2: DIRECTED DECIMAL EULER-MACLAURIN CERTIFICATE (d=32, 420 DIGITS, ZERO EXTERNAL DEPS) ===")
    r1 = subprocess.run(
        [sys.executable, str(dec_script), "--dimension", "32", "--digits", "420", "--N", "256", "--M", "160", "--out", str(dec_out)],
        cwd=str(repo),
    )
    if r1.returncode != 0:
        raise SystemExit(r1.returncode)

    print("\n=== STEP 2/2: NATIVE 1500-BIT FLINT/ARB CROSS-CERTIFICATION & DETECTION-HORIZON AUDIT ===")
    r2 = subprocess.run([sys.executable, str(arb_script)], cwd=str(repo))
    if r2.returncode != 0:
        raise SystemExit(r2.returncode)

    print(f"\nALL V21.1 CERTIFICATES VERIFIED END-TO-END IN {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
