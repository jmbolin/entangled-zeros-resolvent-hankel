"""
decimal_certify_v22.py
Entangled Zeros V22 — Pure-Python Directed Decimal Interval Certifier (d = 64)

Independent verification of arithmetic Hankel moments b_0..b_{2d} of xi(1/2 + sqrt(u))
at u_0 = 9/4 (s_0 = 2) using ONLY the Python 3 standard library:
  - Directed rounding (ROUND_FLOOR / ROUND_CEILING) via decimal.Context,
  - Exact rational Bernoulli numbers via fractions.Fraction binomial recurrence,
  - Analytic Euler-Maclaurin + Cauchy remainder bounds,
  - Full Hausdorff triple certification at dimension d:
      (1) Unshifted Hankel M_d^(0) = (b_{i+j}),
      (2) Lower-shifted Stieltjes Hankel M_d^(1) = (b_{i+j+1}),
      (3) Upper-boundary Hausdorff Hankel M_d^(upper) = ((4/9)*b_{i+j} - b_{i+j+1}),
  - Exact Shifted Chebyshev Hankel+Toeplitz congruence certification G_d^(Cheb)(R=1/200).

No zeta zeros, FLINT, Arb, mpmath, sympy, or floating-point transcendentals are used.

Author: Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)
Date: December 9, 2026
"""

import argparse
import json
import math
import time
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path


class Interval:
    __slots__ = ("lo", "hi")

    def __init__(self, lo=0, hi=None):
        self.lo = D(lo)
        self.hi = self.lo if hi is None else D(hi)
        if self.lo > self.hi:
            raise ValueError("reversed interval")

    @staticmethod
    def from_fraction(x):
        x = F(x)
        n = D(x.numerator)
        d = D(x.denominator)
        return Interval(DN.divide(n, d), UP.divide(n, d))

    def __add__(self, y):
        y = as_i(y)
        return Interval(DN.add(self.lo, y.lo), UP.add(self.hi, y.hi))

    __radd__ = __add__

    def __neg__(self):
        return Interval(self.hi.copy_negate(), self.lo.copy_negate())

    def __sub__(self, y):
        return self + (-as_i(y))

    def __rsub__(self, y):
        return as_i(y) + (-self)

    def __mul__(self, y):
        y = as_i(y)
        pp = ((self.lo, y.lo), (self.lo, y.hi), (self.hi, y.lo), (self.hi, y.hi))
        return Interval(
            min(DN.multiply(a, b) for a, b in pp),
            max(UP.multiply(a, b) for a, b in pp),
        )

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = as_i(y)
        if y.lo <= 0 <= y.hi:
            raise ZeroDivisionError("interval contains zero")
        return self * Interval(DN.divide(D(1), y.hi), UP.divide(D(1), y.lo))

    def ln(self):
        if self.lo <= 0:
            raise ValueError("log of nonpositive interval")
        return Interval(NE.next_minus(NE.ln(self.lo)), NE.next_plus(NE.ln(self.hi)))

    def widen(self, e):
        e = as_i(e)
        return self + Interval(e.hi.copy_negate(), e.hi)

    def export(self):
        return [str(self.lo), str(self.hi)]


def as_i(x):
    if isinstance(x, Interval):
        return x
    if isinstance(x, F):
        return Interval.from_fraction(x)
    return Interval(x)


def set_precision(p):
    global DN, UP, NE
    DN = Context(prec=p, rounding=ROUND_FLOOR)
    UP = Context(prec=p, rounding=ROUND_CEILING)
    NE = Context(prec=p, rounding=ROUND_HALF_EVEN)


_BERNOULLI_EVEN_CACHE = [F(1)]


def _ensure_bernoulli_even(max_k):
    """Compute exact rational Bernoulli numbers B_{2k} (k >= 1) via binomial recurrence."""
    while len(_BERNOULLI_EVEN_CACHE) <= max_k:
        m = 2 * len(_BERNOULLI_EVEN_CACHE)
        s = F(1) + F(m + 1, 1) * F(-1, 2)
        for r in range(1, m // 2):
            s += math.comb(m + 1, 2 * r) * _BERNOULLI_EVEN_CACHE[r]
        _BERNOULLI_EVEN_CACHE.append(-s / (m + 1))


@lru_cache(None)
def B(k):
    _ensure_bernoulli_even(k)
    return _BERNOULLI_EVEN_CACHE[k]


def atan_inv(q, n):
    x = Interval(0)
    for k in range(n):
        x += F((-1) ** k, (2 * k + 1) * q ** (2 * k + 1))
    return x.widen(F(1, (2 * n + 1) * q ** (2 * n + 1)))


def convolve(a, b, K):
    return [sum((a[j] * b[i - j] for j in range(i + 1)), Interval(0)) for i in range(K + 1)]


def exp_linear(v, K):
    a = [Interval(1)]
    for j in range(1, K + 1):
        a.append(a[-1] * v / j)
    return a


def zeta_series_at_2(K, N, M):
    """Taylor coefficients of zeta(2 + t) through t^K via Euler-Maclaurin + Cauchy bound on |t| = 1/2."""
    result = [Interval(0) for _ in range(K + 1)]
    for n in range(1, N):
        a = exp_linear(-Interval(n).ln(), K)
        inv_n2 = F(1, n * n)
        for j in range(K + 1):
            result[j] += a[j] * inv_n2
    bracket = [as_i(F((-1) ** j, N)) for j in range(K + 1)]
    bracket[0] += F(1, 2 * N * N)
    rising = [1] + [0] * K
    degree = 0
    nextfactor = 2
    for k in range(1, M + 1):
        while degree < 2 * k - 1:
            rising = [nextfactor * rising[j] + (rising[j - 1] if j else 0) for j in range(K + 1)]
            degree += 1
            nextfactor += 1
        weight = B(k) / math.factorial(2 * k) / (N ** (2 * k + 1))
        for j in range(min(K, degree) + 1):
            bracket[j] += weight * rising[j]
    expN = exp_linear(-Interval(N).ln(), K)
    tail = convolve(bracket, expN, K)
    E = F(2 * math.factorial(2 * M + 2), (6 * N) ** (2 * M))
    return [(result[j] + tail[j]).widen(E * (2 ** j)) for j in range(K + 1)], E


def zeta_integer(s, N, M):
    v = sum((as_i(F(1, n ** s)) for n in range(1, N)), Interval(0))
    v += F(1, (s - 1) * (N ** (s - 1)))
    v += F(1, 2 * (N ** s))
    for k in range(1, M + 1):
        v += B(k) * F(math.comb(s + 2 * k - 2, 2 * k - 1), 2 * k * (N ** (s + 2 * k - 1)))
    rise = math.prod(range(s, s + 2 * M))
    err = F(4 * rise, (6 ** (2 * M)) * (N ** (s + 2 * M - 1)) * (s + 2 * M - 1))
    return v.widen(err)


def euler_gamma(N, M):
    v = sum((as_i(F(1, n)) for n in range(1, N)), Interval(0)) - Interval(N).ln() + F(1, 2 * N)
    for k in range(1, M + 1):
        v += B(k) / (2 * k * (N ** (2 * k)))
    return v.widen(F(4 * math.factorial(2 * M), (6 * N) ** (2 * M)))


def log_series(z, K):
    L = [Interval(0)]
    for n in range(1, K + 1):
        L.append((n * z[n] - sum((j * L[j] * z[n - j] for j in range(1, n)), Interval(0))) / (n * z[0]))
    return L


def compute_moments(d, p, N, M):
    """Compute K = 2*d + 1 moments b_0..b_{2d} so H_0, H_1, and H_upper all have full dimension d."""
    K = 2 * d + 1
    set_precision(p)
    Z, E = zeta_series_at_2(K, N, M)
    L = log_series(Z, K)
    pi = 16 * atan_inv(5, p) - 4 * atan_inv(239, p)
    gamma = euler_gamma(N, M)
    L[1] += F(1, 2) + 1 - pi.ln() / 2 - gamma / 2
    for j in range(2, K + 1):
        L[j] += F((-1) ** (j + 1), j) * (1 + F(1, 2 ** j)) + zeta_integer(j, N, M) * F((-1) ** j, j * (2 ** j))
    # Lagrange inversion: x = t(3 + t)
    b = []
    for n in range(1, K + 1):
        c = sum(
            (L[j] * F(j * ((-1) ** (n - j)) * math.comb(2 * n - j - 1, n - j), n * (3 ** (2 * n - j))) for j in range(1, n + 1)),
            Interval(0),
        )
        b.append(((-1) ** (n - 1)) * n * c)
    return b, E


def ldl_matrix(mat):
    d = len(mat)
    L = [[Interval(0) for _ in range(d)] for _ in range(d)]
    P = []
    for i in range(d):
        for j in range(i + 1):
            v = mat[i][j]
            for k in range(j):
                v -= L[i][k] * L[j][k] * P[k]
            if i == j:
                P.append(v)
                L[i][j] = Interval(1)
                if v.lo <= 0:
                    return P
            else:
                L[i][j] = v / P[j]
    return P


def chebyshev_shifted_coeffs(K):
    """Exact integer coefficients of shifted Chebyshev polynomials T_k*(x) = T_k(2x - 1)."""
    T = [[1], [-1, 2]]
    for k in range(2, K):
        p1, p2 = T[k - 1], T[k - 2]
        cur = [0] * (k + 1)
        for m, c in enumerate(p1):
            cur[m] -= 2 * c
            cur[m + 1] += 4 * c
        for m, c in enumerate(p2):
            cur[m] -= c
        T.append(cur)
    return T


def build_cheb_gram(moments, d, R_inv):
    T = chebyshev_shifted_coeffs(2 * d)
    norm = moments[0]
    bx = [moments[m] * (R_inv ** m) / norm for m in range(2 * d)]
    bt = []
    for k in range(2 * d):
        s = Interval(0)
        for m, c in enumerate(T[k]):
            s += bx[m] * c
        bt.append(s)
    half = F(1, 2)
    return [[(bt[i + j] + bt[abs(i - j)]) * half for j in range(d)] for i in range(d)]


def build_monomial_hankel(moments, d, scale=200):
    norm = moments[0]
    return [[moments[i + j] * (scale ** (i + j)) / norm for j in range(d)] for i in range(d)]


def main():
    t0 = time.time()
    parser = argparse.ArgumentParser()
    parser.add_argument("--dimension", type=int, default=64)
    parser.add_argument("--digits", type=int, default=720)
    parser.add_argument("--N", type=int, default=512)
    parser.add_argument("--M", type=int, default=300)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    if min(args.dimension, args.digits, args.N, args.M) < 1 or args.N < 2:
        raise ValueError("invalid parameters")

    b, E = compute_moments(args.dimension, args.digits, args.N, args.M)
    d = args.dimension
    inv_u0 = F(4, 9)
    b_shift0 = b[: 2 * d]
    b_shift1 = b[1 : 2 * d + 1]
    b_upper = [b[k] * inv_u0 - b[k + 1] for k in range(2 * d)]

    results = {}
    for name, seq in [("shift_0", b_shift0), ("shift_1", b_shift1), ("upper_hausdorff", b_upper)]:
        P_cheb = ldl_matrix(build_cheb_gram(seq, d, 200))
        P_mono = ldl_matrix(build_monomial_hankel(seq, d, 200))
        results[name] = {
            "certified_chebyshev": len(P_cheb) == d and all(x.lo > 0 for x in P_cheb),
            "certified_monomial": len(P_mono) == d and all(x.lo > 0 for x in P_mono),
            "chebyshev_pivot_last": P_cheb[-1].export() if P_cheb else None,
            "monomial_pivot_last": P_mono[-1].export() if P_mono else None,
        }

    elapsed = round(time.time() - t0, 3)
    obj = {
        "suite": "Entangled Zeros V22 — Pure-Python Directed Decimal Hausdorff Certifier",
        "author": "Jason Matthew Bolin (ORCID: 0009-0003-6792-0370)",
        "method": "Decimal directed interval + exact Fraction Bernoulli + analytic Euler-Maclaurin remainder",
        "dimension": d,
        "moments_count": len(b),
        "digits": args.digits,
        "N": args.N,
        "M": args.M,
        "elapsed_seconds": elapsed,
        "zeta_remainder_bound": as_i(E).export(),
        "hausdorff_triple": results,
        "moments": [x.export() for x in b],
    }
    Path(args.out).write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")
    all_ok = all(r["certified_chebyshev"] and r["certified_monomial"] for r in results.values())
    print(
        f"Decimal V22 d={d} | H0_cheb={results['shift_0']['certified_chebyshev']} "
        f"H1_cheb={results['shift_1']['certified_chebyshev']} "
        f"Hup_cheb={results['upper_hausdorff']['certified_chebyshev']} "
        f"| monomial_all={all(r['certified_monomial'] for r in results.values())} "
        f"| elapsed={elapsed}s"
    )
    if not all_ok:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
