"""Exact continuous envelopes. Python 3.9+, standard library. Run without -O."""
from fractions import Fraction as Q
from math import comb, lcm
from pathlib import Path
import json


def rows(m):
    """Scaled Bernstein coefficients of 1,h,h^2,h^3,h^6 on each interval."""
    out = []
    for k in range(m):
        a, step = 1 + Q(3*k,2*m), Q(3,2*m)
        for i in range(7):
            def coeff(j):
                return sum(comb(j,r)*a**(j-r)*step**r*Q(comb(i,r),comb(6,r))
                           for r in range(min(j,i)+1))
            row = [coeff(j) for j in (0,1,2,3,6)]
            scale = lcm(*(x.denominator for x in row))
            out.append(tuple(int(x*scale) for x in row))
    assert all(v[3] > 0 for v in out)
    return out


UNIT = 10**10


def upper(poly, basis):
    """Upper bound in units 1/UNIT for poly(h)/h^3, rounded toward +infinity."""
    scale = lcm(*(x.denominator for x in poly))
    a,b,c,d,e = [int(x*scale)*UNIT for x in poly]
    return max(-((-a*u-b*v-c*w-d*x-e*y)//(scale*x)) for u,v,w,x,y in basis)


def bound(data, lam, nw=20, nh=1):
    def unpack(key):
        return [Q(x,10**7) for x in data[key]]
    alpha,beta,e = unpack("global")
    g,b,t = map(unpack, ("g","b","slope"))
    n = len(t)
    assert len(g) == len(b) == n+1 and min(t) >= 0
    A,B = alpha+e+3*lam,beta+3*lam
    D,C = A*B-e**2/4,A+B-e
    assert A > 0 and D > 0 and C > 0
    basis = rows(nh)
    dry = -4*lam/25
    dry_units = -((-dry*UNIT)//1)
    T = Q(0)
    total = 0
    for i in range(n):
        for k in (i,i+1):
            d = Q(k,2*n)
            if k == i+1:
                T += t[i]/(2*n)
            for j in range(nw+1):
                w = Q(j,4*nw)
                top = dry_units
                for s in (-1,1):
                    z = s*w*t[i]-b[k]
                    wet = [(B*d*d-e*d*T+A*T*T+A*z*z)/(4*D),
                           2*A*z*beta/(4*D), A*beta**2/(4*D)-lam,
                           g[k]*(e*T-2*B*d)/(4*D), B*g[k]**2/(4*D)]
                    u,v = z+(beta-alpha)/2,(alpha+beta)/2
                    single = [((d-T)**2+u**2)/(4*C), 2*u*v/(4*C)-lam/2,
                              v*v/(4*C)-lam/2, -2*(d-T)*g[k]/(4*C), g[k]**2/(4*C)]
                    top = max(top,upper(wet,basis),upper(single,basis))
                total += top*(1 if j in (0,nw) else 2)
    return Q(120*total,4*n*nw*UNIT)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    tab = json.loads(Path(__file__).with_name('multipliers.json').read_text())
    for problem,lam in [('load',Q(0)),('friction',Q(1,120)/Q(3497,10000))]:
        result = bound(tab[problem],lam)
        print(problem, result, float(result))
        assert result < (Q(1635124,10**6) if not lam else Q(0))
