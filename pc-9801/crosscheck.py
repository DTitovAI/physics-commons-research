"""Exact tests of the orientation of the winding comparison."""
from fractions import Fraction as F
from random import Random
rng = Random(741)
assert __debug__

def mul(u,v):
    x,y = u
    a,b = v
    return x*a-y*b, x*b+y*a

def samples(roots,sign):
    # With t=tan(x/2), the chord factor through p,r is
    # 2[(1-cos x) - (p+r)sin x + p*r(1+cos x)] = 4(t-p)(t-r)/(1+t^2).
    # Integer coefficients after positive denominator clearing.
    poly = {0:(sign,0)}
    for p,r in zip(roots[::2],roots[1::2]):
        a,b,c,d = p.numerator,p.denominator,r.numerator,r.denominator
        factor = {1:(a*c-b*d,a*d+b*c),0:(2*(b*d+a*c),0),-1:(a*c-b*d,-a*d-b*c)}
        nxt = {}
        for i,u in poly.items():
            for j,v in factor.items():
                X,Y = nxt.get(i+j,(0,0))
                x,y = mul(u,v)
                nxt[i+j] = (x+X,y+Y)
        poly = nxt
    N = len(roots)//2
    up,down = [],[]
    for i,t in enumerate(roots):
        p,q = t.numerator,t.denominator
        z,d = (q*q-p*p,2*p*q),p*p+q*q
        u = (1,0)
        s,h = poly[0][0]*d**N,0
        for k in range(1,N+1):
            u = mul(u,z)
            x,y = mul(poly[k],u)
            s += 2*x*d**(N-k)
            h += 2*y*d**(N-k)
        assert s==0
        # dt/dx>0. The sign of the product derivative alternates.
        (down if sign*(-1)**i>0 else up).append(F(h,d**N))
    return sorted(up),sorted(down),poly[0][0]

cases = reversed_fails = means = 0
for k in range(1,9):
    for repeat in range(18):
        R = sorted(F(j,13) for j in rng.sample(range(-96,97),2*k))
        if repeat>11:
            R = [F(int(x)+1 if x>0 else int(x)-1) + x/10**(repeat-8) for x in R]
        if repeat==17:
            R = [F(1)+x/10**30 for x in R]
        for sign in (1,-1):
            up,down,m = samples(R,sign)
            assert all(a<=b for a,b in zip(up,down))
            cases += 1
            reversed_fails += int(max(up)<max(down))
            means += int(m!=0)
assert reversed_fails>250
print('Exact winding comparisons',cases,'including nonzero mean',means)
print('Reversing the crossing test fails',reversed_fails,'times')
# Mean-zero pole and nonzero-mean equality cases of the backward comparison.
from math import sin,cos,isclose
for j in range(1,50):
    m = F(j,13)
    for dt in [0.001,0.1,0.5,1]:
        a = m*dt/2
        q = m*cos(a)/sin(a)
        assert isclose((m*m+q*q)/2,m*m/(2*sin(a)**2),rel_tol=1e-13)
        assert isclose((2/dt)**2/2,2/dt**2,rel_tol=1e-13)
print('Riccati comparison equality checks',49*4)
