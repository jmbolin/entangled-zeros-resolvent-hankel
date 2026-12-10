"""Directed Decimal interval certificates for arithmetic Hankel moments at s=2.
No zeta zeros, Arb, mpmath, sympy, or floating-point transcendentals are used.
Analytic remainder bounds are documented in paper/Entangled_Zeros_IV.tex.
Python Decimal ln is correctly rounded (ROUND_HALF_EVEN); widen by one ulp.
Exact rational Bernoulli numbers are generated natively via fractions.Fraction.
"""
import argparse, json, math, time
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache

class Interval:
    def __init__(self, lo=0, hi=None):
        self.lo=D(lo); self.hi=self.lo if hi is None else D(hi)
        if self.lo>self.hi: raise ValueError('reversed interval')
    @staticmethod
    def from_fraction(x):
        x=F(x); n=D(x.numerator); d=D(x.denominator)
        return Interval(DN.divide(n,d),UP.divide(n,d))
    def __add__(self,y):
        y=as_i(y); return Interval(DN.add(self.lo,y.lo),UP.add(self.hi,y.hi))
    __radd__=__add__
    def __neg__(self): return Interval(self.hi.copy_negate(),self.lo.copy_negate())
    def __sub__(self,y): return self+-as_i(y)
    def __rsub__(self,y): return as_i(y)+-self
    def __mul__(self,y):
        y=as_i(y); pp=[(a,b) for a in (self.lo,self.hi) for b in (y.lo,y.hi)]
        return Interval(min(DN.multiply(a,b) for a,b in pp),max(UP.multiply(a,b) for a,b in pp))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=as_i(y)
        if y.lo<=0<=y.hi: raise ZeroDivisionError('interval contains zero')
        return self*Interval(DN.divide(D(1),y.hi),UP.divide(D(1),y.lo))
    def ln(self):
        if self.lo<=0:raise ValueError('log of nonpositive interval')
        return Interval(NE.next_minus(NE.ln(self.lo)),NE.next_plus(NE.ln(self.hi)))
    def widen(self,e):
        e=as_i(e);return self+Interval(e.hi.copy_negate(),e.hi)
    def export(self):return [str(self.lo),str(self.hi)]

def as_i(x):
    return x if isinstance(x,Interval) else Interval.from_fraction(x) if isinstance(x,F) else Interval(x)

def set_precision(p):
    global DN,UP,NE
    DN=Context(prec=p,rounding=ROUND_FLOOR);UP=Context(prec=p,rounding=ROUND_CEILING);NE=Context(prec=p,rounding=ROUND_HALF_EVEN)

_BERNOULLI_EVEN_CACHE = [F(1)]


def _ensure_bernoulli_even(max_k):
    """Compute exact rational Bernoulli numbers B_{2k} (k >= 1) via the classical binomial recurrence."""
    while len(_BERNOULLI_EVEN_CACHE) <= max_k:
        m = 2 * len(_BERNOULLI_EVEN_CACHE)
        # sum_{j=0}^{m-1} C(m+1, j) B_j = 0; B_0 = 1, B_1 = -1/2, odd B_{2r+1} = 0 for r >= 1
        s = F(1) + F(m + 1, 1) * F(-1, 2)
        for r in range(1, m // 2):
            s += math.comb(m + 1, 2 * r) * _BERNOULLI_EVEN_CACHE[r]
        _BERNOULLI_EVEN_CACHE.append(-s / (m + 1))


@lru_cache(None)
def B(k):
    _ensure_bernoulli_even(k)
    return _BERNOULLI_EVEN_CACHE[k]

def atan_inv(q, n):
    # Alternating series with exact first omitted term as error.
    x=Interval(0)
    for k in range(n):x+=F((-1)**k,(2*k+1)*q**(2*k+1))
    return x.widen(F(1,(2*n+1)*q**(2*n+1)))

def convolve(a,b,K):
    return [sum((a[j]*b[i-j] for j in range(i+1)),Interval(0)) for i in range(K+1)]

def exp_linear(v,K):
    a=[Interval(1)]
    for j in range(1,K+1):a.append(a[-1]*v/j)
    return a

def zeta_series_at_2(K,N,M):
    """Taylor coefficients through K. Euler–Maclaurin + Cauchy on |s-2|=1/2."""
    result=[Interval(0) for _ in range(K+1)]
    for n in range(1,N):
        a=exp_linear(-Interval(n).ln(),K)
        for j in range(K+1): result[j]+=a[j]/(n*n)
    # N^-t times [1/(N(1+t)) + 1/(2N²) + corrections].
    bracket=[as_i(F((-1)**j,N)) for j in range(K+1)]
    bracket[0]+=F(1,2*N*N)
    rising=[1]+[0]*K;degree=0;nextfactor=2
    for k in range(1,M+1):
        while degree<2*k-1:
            rising=[nextfactor*rising[j]+(rising[j-1] if j else 0) for j in range(K+1)]
            degree+=1;nextfactor+=1
        weight=B(k)/math.factorial(2*k)/N**(2*k+1)
        for j in range(min(K,degree)+1):bracket[j]+=weight*rising[j]
    expN=exp_linear(-Interval(N).ln(),K)
    tail=convolve(bracket,expN,K)
    # sup |R_M| <= 2(2M+2)!/(6N)^(2M); Cauchy coefficient radius=1/2.
    E=F(2*math.factorial(2*M+2),(6*N)**(2*M))
    return [(result[j]+tail[j]).widen(E*2**j) for j in range(K+1)],E

def zeta_integer(s,N,M):
    v=sum((as_i(F(1,n**s)) for n in range(1,N)),Interval(0))
    v+=F(1,(s-1)*N**(s-1));v+=F(1,2*N**s)
    for k in range(1,M+1):
        v+=B(k)*F(math.comb(s+2*k-2,2*k-1),2*k*N**(s+2*k-1))
    rise=math.prod(range(s,s+2*M))
    # 4/(6^(2M)) bounds 2*zeta(2M)/(2*pi)^(2M).
    err=F(4*rise,6**(2*M)*N**(s+2*M-1)*(s+2*M-1))
    return v.widen(err)

def euler_gamma(N,M):
    v=sum((as_i(F(1,n)) for n in range(1,N)),Interval(0))-Interval(N).ln()+F(1,2*N)
    for k in range(1,M+1):v+=B(k)/ (2*k*N**(2*k))
    return v.widen(F(4*math.factorial(2*M),(6*N)**(2*M)))

def log_series(z,K):
    # For L=log z, coefficient recursion z L'=z'. Constant not needed.
    L=[Interval(0)]
    for n in range(1,K+1):
        L.append((n*z[n]-sum((j*L[j]*z[n-j] for j in range(1,n)),Interval(0)))/(n*z[0]))
    return L

def compute_moments(d,p,N,M):
    K=2*d;set_precision(p)
    Z,E=zeta_series_at_2(K,N,M)
    L=log_series(Z,K)
    pi=16*atan_inv(5,p)-4*atan_inv(239,p)
    gamma=euler_gamma(N,M)
    L[1]+=F(1,2)+1-pi.ln()/2-gamma/2
    for j in range(2,K+1):
        # log(2+t)+log(1+t)+log Gamma(1+t/2)
        L[j]+=F((-1)**(j+1),j)*(1+F(1,2**j))+zeta_integer(j,N,M)*F((-1)**j,j*2**j)
    # Lagrange inversion: x=t(3+t); [x^n]t^j=(j/n)(-1)^(n-j)C(2n-j-1,n-j)/3^(2n-j).
    b=[]
    for n in range(1,K+1):
        c=sum((L[j]*F(j*(-1)**(n-j)*math.comb(2*n-j-1,n-j),n*3**(2*n-j)) for j in range(1,n+1)),Interval(0))
        b.append((-1)**(n-1)*n*c)
    return b,E

def ldl(b,d,shift):
    L=[[Interval(0) for _ in range(d)] for _ in range(d)];P=[]
    for i in range(d):
        for j in range(i+1):
            v=b[i+j+shift]*200**(i+j)/b[shift]
            for k in range(j):v-=L[i][k]*L[j][k]*P[k]
            if i==j:
                P.append(v);L[i][j]=Interval(1)
                if v.lo<=0:return P
            else:L[i][j]=v/P[j]
    return P

def main():
    p=argparse.ArgumentParser();p.add_argument('--dimension',type=int,default=32);p.add_argument('--digits',type=int,default=420);p.add_argument('--N',type=int,default=256);p.add_argument('--M',type=int,default=160);p.add_argument('--out',required=True);args=p.parse_args()
    if min(args.dimension,args.digits,args.N,args.M)<1 or args.N<2:raise ValueError('invalid parameters')
    b,E=compute_moments(args.dimension,args.digits,args.N,args.M)
    obj={'method':'Decimal directed interval + exact Bernoulli + analytic Euler–Maclaurin remainder','dimension':args.dimension,'digits':args.digits,'N':args.N,'M':args.M,'zeta_remainder_bound':as_i(E).export(),'moments':[x.export() for x in b]}
    for s in [0,1]:
        P=ldl(b,args.dimension,s);obj[f'pivots_shift_{s}']=[x.export() for x in P];obj[f'certified_shift_{s}']=len(P)==args.dimension and all(x.lo>0 for x in P)
    Path(args.out).write_text(json.dumps(obj,indent=2)+'\n')
    print('certified',obj['certified_shift_0'],obj['certified_shift_1'],'dimension',args.dimension)
    if not all(obj[f'certified_shift_{s}'] for s in [0,1]):raise SystemExit(2)

if __name__=='__main__':main()
