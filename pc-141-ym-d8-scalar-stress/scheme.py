"""Test position-scheme reversions, both legs, and the previous absolute observable."""
import json
from fractions import Fraction as F
from itertools import product
N = 7
def poly(*x):
    return list(map(F, x[:N])) + [F(0)]*max(0,N-len(x))
def add(a,b):
    return [i+j for i,j in zip(a,b)]
def mul(a,b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(N)]
def subst(a,b):
    t = poly()
    for i in reversed(a):
        t = add(mul(t,b),poly(i))
    return t
def reciprocal(a):
    assert a[0] == 1
    r = poly(1)
    for k in range(1,N):
        r[k] = -mul(a,r)[k]
    assert mul(a,r) == poly(1)
    return r

u = poly(0,1)
b = F(11,9)
a, c = F(12)*b*b, F(-7,3)
examples = dropped = 0
six = set()
for v2,v3,z in product(range(-2,3),range(-2,3),[-1,1,2]):
    f2,f3 = -v2,2*v2*v2-v3
    f = poly(0,1,f2,f3,1,-1)
    v = poly(0,1,v2,v3)
    assert subst(v,f)[:4] == subst(f,v)[:4] == u[:4]
    pressure = subst(poly(0,0,0,0,a,0,c),f)
    assert pressure[5:] == [4*a*f2,c+a*(4*f3+6*f2*f2)]
    six.add(pressure[6])
    leg = poly(1,z,3,-2)
    tensor = subst(poly(2,0,-b,0,7),f)
    trace = subst(poly(0,0,0,0,-2*b*b),f)
    assert mul(mul(tensor,leg),reciprocal(leg)) == tensor
    assert mul(mul(trace,leg),reciprocal(leg)) == trace
    assert tensor[:3] == [2,0,-b] and trace[:5] == [0,0,0,0,-2*b*b]
    assert mul(tensor,leg)[1] != tensor[1]
    dropped += 1
    scalar_ratio = subst(poly(1,0,4*b),f)
    norm = mul(mul(leg,leg),poly(1,0,-5))
    assert mul(mul(scalar_ratio,norm),reciprocal(norm))[:3] == [1,0,4*b]
    examples += 1
assert len(six)>1
print(json.dumps(dict(conversions=examples,missing_output_leg_detected=dropped,distinct_degree_six_examples=len(six))))
