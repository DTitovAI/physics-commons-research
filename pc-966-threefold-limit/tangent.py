"""Scalar integral bounds for the threefold radial-tangency exclusion.
Run python3 tangent.py with python-flint. No input data or sampled solutions.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
from flint import arb, ctx

ctx.prec = 100
N = 256
PI = arb.pi()
ZERO = arb(0)
A = arb(2)/3
M = F(22,5)

def real(x):
    return arb(x.numerator)/x.denominator

@lru_cache(256)
def grids(z):
    t = real(z)/N
    exp = [(-A*t*i).exp() for i in range(N+1)]
    th = [(t*i/2).tanh() for i in range(N+1)]
    return exp, th

@lru_cache(512)
def angles(z,r):
    # phi(z,r,i/N), extended by saturation at pi/2.
    if r == 0:
        return [ZERO]*(N+1)
    d = real(z*r)
    if d > PI/2:
        return [PI/2]*(N+1)
    assert d < PI/2
    if not z:
        v = 2*real(r)*N
        return [PI/2]+[(v/i).atan() for i in range(1,N+1)]
    v = d.tan()
    return [PI/2]+[(v/u).atan() for u in grids(z)[1][1:]]

def lower(x,y,d,D):
    # Integrate over [0,y] with left heights and right exponential
    # for the subtracted part, over [0,M-y] with right ends for the added part.
    w,t = grids(y)
    if D > PI/2:
        high = [PI/2]*N
        top = PI/2
    else:
        assert D < PI/2
        top = D
        b = top.tan()
        high = [PI/2]+[(b/u).atan() for u in t[1:N]]
    neg = real(y)*sum((ang-d)/v for ang,v in zip(high,w[1:]))/N
    pos = ZERO
    if y < M:
        w,t = grids(M-y)
        b = d.tan()
        pos = real(M-y)*sum(v*((b/u).atan()-top).max(ZERO)
                             for v,u in zip(w[1:],t[1:]))/N
    return d/PI + (1-d/PI)*(-A*real(M-x)).exp() + A*(pos-neg)/(2*PI)

def certify(x,y,r,R):
    d = real(x*r)
    D = real(y*R)
    if d > PI/2:
        return "empty"
    assert d < PI/2
    top = D.min(PI/2)
    base = -real(r)*2*arb(2).log()*(1-2*top**2/(3*PI**2))
    small = angles(y,R/2)
    high = angles(y,R)
    low = angles(x,r)
    wx = grids(x)[0]
    wy = grids(y)[0]
    total = ZERO
    den = ZERO
    acc = N*base - sum(low[1:N])
    for i in range(N):
        # t lies in [i/N,(i+1)/N], j/N is the lower bound on 1-t.
        j = N-1-i
        acc += 2*small[i]
        total += wx[i]*(acc+N*high[j]).max(ZERO)
        den += i*wy[i+1]
        if j:
            acc += low[j]
    upper = total/(2*PI*den) + arb(1)/1000
    if upper < arb(1)/3:
        return "speed"
    if upper < lower(x,y,d,D):
        return "layers"
    return None

def verify():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    assert 3*PI/2 < 7*arb(2).log()
    count = Counter()
    def recur(x,y,r,R,k):
        result = certify(x,y,r,R)
        if result:
            count[result] += 1
            count["depth"] = max(count["depth"],k)
            return
        assert k < 27,(x,y,r,R)
        if y-x > 6*(R-r):
            m = (x+y)/2
            recur(x,m,r,R,k+1)
            recur(m,y,r,R,k+1)
        else:
            m = (r+R)/2
            recur(x,y,r,m,k+1)
            recur(x,y,m,R,k+1)
    recur(F(0),M,F(0),F(7),0)
    print("All boxes certified with margin 1/1000.",dict(count))

if __name__ == "__main__":
    verify()
