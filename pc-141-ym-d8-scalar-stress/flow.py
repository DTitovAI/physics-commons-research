"""Exact scale transport, independent choices of higher coefficients."""
import json
from fractions import Fraction as F
from math import factorial

order = 10
def poly(*a):
    return list(map(F, a[:order+1])) + [F(0)]*max(0,order+1-len(a))
def add(a,b):
    return [x+y for x,y in zip(a,b)]
def times(a,c):
    return [x*c for x in a]
def mul(a,b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(order+1)]
def subst(a,b):
    out = poly()
    for x in reversed(a):
        out = add(mul(out,b),poly(x))
    return out
u = poly(0,1)
def deriv(a):
    return poly(*(i*a[i] for i in range(1,order+1)))
def generate(a):
    return mul(beta,deriv(a))
def translate(a,h):
    out = poly()
    for k in range(order+1):
        out = add(out,times(a,F(h**k,factorial(k))))
        a = generate(a)
    return out

tests = 0
for b in [F(1,3),F(11,4),F(2)]:
    for k in [-2,0,3]:
        beta = poly(0,0,0,b,k,-3,1)
        p = poly(4,0,-2*b,k,11,-5,3,1)
        q = generate(p)
        assert q[:5] == [0,0,0,0,-4*b*b]
        # Trace estimate obtained instead from the anomaly times SS -> S.
        # Work in units of Omega = 2*pi^2.
        assert -b/2*(2*4*b) == q[4]
        # Extract the scale substitution via the fourth root normal coordinate.
        coord = poly(0,1,k,4,6,7)
        D = mul(mul(coord,coord),mul(coord,coord))
        for h in [F(-3,2),F(1),F(1,5)]:
            flow = translate(u,h)
            assert flow[:4] == [0,1,0,b*h]
            assert subst(coord,flow) == translate(coord,h)
            assert subst(flow,translate(u,-h)) == u
            assert subst(D,flow)[6] - D[6] == 4*b*h
            assert subst(D,flow)[6] - D[6] != -2*b*h
            assert subst(p,flow)[4] - p[4] == -4*b*b*h
            t = F(13,7)
            assert translate(p,h-t) == subst(translate(p,-t),flow)
            # Exact integral of q(t-s) for s from 0 to h.
            a = translate(q,-t)
            value = poly()
            for j in range(order+1):
                value = add(value,times(a,F(h**(j+1),factorial(j+1))))
                a = generate(a)
            assert value == add(translate(p,h-t),times(translate(p,-t),-1))
            tests += 1
print(json.dumps(dict(tests=tests,degree=order,scalar_log_over_b=4,trace_omega_over_b_squared=-4,wrong_log_rejected=True)))
