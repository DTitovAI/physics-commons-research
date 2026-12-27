"""Exact Fourier / transverse Lie jets in a test problem, c=1 and nu=-3."""
from fractions import Fraction as F
from math import factorial
assert __debug__
order = 20
nu = -3
# Keys (x power, y power, frequency, power of i mod 2).
def put(poly, key, scalar):
    a,b,k,j = key
    if not scalar or a > order:
        return
    assert min(a,b) >= 0
    key = (a,b,k,j%2)
    poly[key] = poly.get(key,0) + F(scalar)*(-1)**((j//2)%2)
    if poly[key] == 0:
        del poly[key]

def basis():
    h = {}
    put(h,(0,2,0,0),F(1,2))
    put(h,(2,0,0,0),-F(1,2))
    for k in (-1,1):
        put(h,(4,0,k,0),F(1,2))
        put(h,(6,2,2*k,1),-F(k,2))
    put(h,(5,1,0,0),F(1,3))
    return h

def bracket(u,w):
    out = {}
    for (a,b,k,h),v in u.items():
        for (d,e,l,j),r in w.items():
            put(out,(a+d+2,b+e-1,k+l,h+j),v*r*(a*e-b*d))
    return out

def transform(w, sign=-1):
    h = basis()
    total = h.copy()
    z = bracket(h,w)
    for (a,b,k,j),v in w.items():
        put(z,(a,b,k,j+1),sign*nu*k*v)
    r = 1
    while z:
        for key,v in z.items():
            put(total,key,v/factorial(r))
        z = bracket(z,w)
        r += 1
    return total

w = {}
for a in range(4,order+1):
    jets = transform(w)
    assert not any(d<a and k for d,e,k,j in jets)
    for (d,e,k,j),v in jets.items():
        if d == a and k:
            put(w,(d,e,k,j-1),v/(nu*k))
final = transform(w)
assert not any(k or j for _,_,k,j in final)
assert any(a==4 and k for a,_,k,_ in transform(w,1))
assert final[(0,2,0,0)] == F(1,2) and final[(2,0,0,0)] == -F(1,2)
assert any(a >= 10 for a,b,k,j in final)
print("Jet test through order",order,"generator terms",len(w),"mean terms",len(final))
print("All oscillations cancelled. Wrong clock sign detected at order four.")
