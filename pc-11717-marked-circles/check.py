"""Deterministic lower-bound certificate for PC-11717. Python 3.9+, standard library only."""
from math import factorial, isqrt
from fractions import Fraction as F

# The interval [lo/Q, hi/Q] includes both endpoints. Integer // is floor.
Q = 10**130
K, H = 256, 96
r = F(71,20)
jlo = F(24048,10000)
rates = (2,96,90,35,4)

class I:
    __slots__ = ("lo","hi")
    def __init__(self,lo,hi):
        assert lo <= hi
        self.lo, self.hi = lo,hi
    def __add__(a,b):
        b = iv(b)
        return I(a.lo+b.lo, a.hi+b.hi)
    __radd__ = __add__
    def __neg__(a): return I(-a.hi,-a.lo)
    def __sub__(a,b): return a+(-iv(b))
    def __rsub__(a,b): return iv(b)+(-a)
    def __mul__(a,b):
        b = iv(b)
        p = [a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi]
        return I(min(p)//Q,-(-max(p)//Q))
    __rmul__ = __mul__
    def __truediv__(a,b):
        b = iv(b)
        assert b.lo > 0
        return a*I(Q*Q//b.hi,-(-Q*Q//b.lo))
    def root(a):
        assert a.lo>=0
        return I(isqrt(Q*a.lo),isqrt(Q*a.hi)+1)
    def expminus(a):
        # For 0 <= x <= 128, (1-x/N)^N <= e^-x <= (1+x/N)^-N.
        assert 0 <= a.lo and a.hi <= 128*Q
        b = a / (2**110)
        x,y = 1-b,iv(1)/(1+b)
        assert x.lo>0
        for _ in range(110):
            x,y = x*x,y*y
        return I(x.lo,y.hi)

def iv(t):
    if isinstance(t,I): return t
    assert isinstance(t,(int,F))
    return I(t.numerator*Q//t.denominator,-((-t.numerator*Q)//t.denominator))

def J(n,x):
    # Consecutive partial sums, with alternating decreasing tail.
    def term(k):
        return (-1)**k*(x/2)**(2*k+n)/(factorial(k)*factorial(k+n))
    assert x*x < 4*81*(81+n)
    upper = sum(term(i) for i in range(81))
    lower = upper+term(81)
    return I(iv(lower).lo,iv(upper).hi)

def powers(y):
    res = [iv(1)]
    for _ in range(K): res.append(res[-1]*y)
    return res

def logder(v):
    # Series of 1/v and z v'/v.
    inv = [iv(1)/v[0]]
    lg = [iv(0)]
    for k in range(1,K+1):
        terms = [v[i]*inv[k-i] for i in range(1,k+1)]
        inv.append(-sum(terms)*inv[0])
        lg.append(sum((i+1)*u for i,u in enumerate(terms)))
    return inv,lg

def pgf(first,logco):
    # If z F'=L F and all coefficients of F are nonnegative,
    # k F[k]=sum_{i=1}^k L[i] F[k-i]. Intersect with [0,infinity).
    low,high = [first.lo],[first.hi]
    assert low[0]>=0
    a,b = [x.lo for x in logco],[x.hi for x in logco]
    for k in range(1,K+1):
        sl=su=0
        for i in range(1,k+1):
            sl += a[i]*(low[k-i] if a[i]>=0 else high[k-i])
            su += b[i]*(high[k-i] if b[i]>=0 else low[k-i])
        low.append(max(0,sl//(k*Q)))
        high.append(-(-su//(k*Q)))
        assert low[-1] <= high[-1]
    return low,high

def display(v):
    # Always round a nonnegative lower endpoint DOWN to 10 decimal places.
    n = v.lo*10**10//Q
    assert n>=0
    return "%d.%010d" % divmod(n,10**10)

def main():
    assert __debug__
    assert jlo*jlo < 8 and J(0,jlo).lo>0 and J(0,r).hi<0
    a = J(0,r)*J(0,r)
    V = [iv(1)-a]+[iv(0)]*K
    W = [iv(r*r/2)]+[iv(0)]*K
    lt = [iv(0)]*(K+1)
    t0 = iv(1)
    for n,p in enumerate(rates,1):
        y = iv(F(1,1+p))
        t0 = t0*y
        pw = powers(1-y)
        X = 2*J(n,r)*J(n,r)
        for i in range(K+1):
            h = X*(y*pw[i]-int(i==0))
            V[i] += h
            W[i] += h*(n*n)
            if i: lt[i] += pw[i]
    invV,lv = logder(V)
    _,lw = logder(W)
    u,_ = pgf(t0,lt)
    assert 0 < sum(u) <= Q
    base = [x+(y-z)/2 for x,y,z in zip(lt,lw,lv)]
    c = t0*(W[0]/V[0]).root()
    prob = iv(0)
    factor = iv(F(7,11)).root()/H  # pi < 22/7
    peak = 0
    for j in range(H,5*H):
        ht = F(j,H)
        d = a*(ht*ht/2)
        logw = [x-i*d*y for i,(x,y) in enumerate(zip(base,invV))]
        lo,w = pgf(c*(d*invV[0]).expminus(),logw)
        peak = max(peak,max(t-s for t,s in zip(w,lo)))
        mass = sum(max(0,x-y) for x,y in zip(u,w))
        assert mass <= Q
        right = F(j+1,H)
        prob += I(mass,mass)*factor*iv(right*right/2).expminus()
        if j%H == H-1:
            print("through height", (j+1)//H, "probability at least",display(prob))
    result = 4*prob/((r-jlo)**2)
    print("nu at least",display(result))
    assert peak*10**20 < Q
    assert result.lo*1000>11*Q
    print("verified nu > 11/1000")
if __name__=="__main__":
    main()
