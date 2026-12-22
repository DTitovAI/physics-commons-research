"""Second rigorous evaluation of the sampling costs.

The phase and error accounting are shared with bounds.py. This replaces the
jet recurrence by formal series, the Hurwitz sums by finite sums plus
midpoint integral majorants, and the Cauchy radius 1/4 by 1/3.
"""
from functools import lru_cache

from flint import arb, arb_series, ctx

import bounds

ctx.prec = 224
ctx.cap = 4

@lru_cache(None)
def powers(ideal, odd):
    offset = arb(int(odd)) / 2
    b = arb("7.1593686" if ideal else "7.15935")
    end = 2048
    values = {}
    for j in range(bounds.J):
        p = 2*j + 1
        # For the convex integrand u^(-p-1) the integral over each
        # unit interval majorizes the value at its midpoint.
        v = 1 / ((end + offset + arb(1)/2)**p * p)
        factor = 2/b * (b/arb.pi())**(p+1)
        for k in range(end, 19, -1):
            if k <= 256:
                values[k, j] = factor*v
            v += 1 / (k + offset)**(p+1)
    return values

@lru_cache(None)
def alternative(ideal, n, loc, kind="shift"):
    b = arb("7.1593686" if ideal else "7.15935")
    odd = kind == "odd"
    shift = int(kind == "shift")
    u = arb(-loc).sqrt() if loc < 0 else arb(loc)/10000000
    x = arb_series([u, 1]) if loc < 0 else u
    z = x*x + shift
    t = z.sqrt()
    num = t*((t*b).cos() if odd else (t*b).sin())
    terms = []
    for k in range(n+1):
        q = (2*k+int(odd))*arb.pi()/(2*b)
        factor = (-1)**k * (-2 if odd else (1 if k == 0 else 2))
        terms.append(factor*num / (b*(z-q*q)))
    scale = powers(ideal, odd)
    for j in range(bounds.J):
        terms.append(num*scale[n,j])
        num *= z
    radius = arb(1)/3
    r = ((u+radius)**2 + shift).sqrt()
    ratio = (r*b/(arb.pi()*n))**2
    bounds.need(ratio < 1)
    tail = 2*r*(b*radius).exp()*b/(arb.pi()**2*n) * ratio**bounds.J/(1-ratio)
    if loc < 0:
        return [([a[d] for a in terms], tail/radius**d) for d in range(4)]
    return [(terms, tail)]

if __name__ == "__main__":
    bounds.rows = alternative
    bounds.auxiliaries()
    bounds.verify(False)
    bounds.verify(True)

