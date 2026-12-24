"""Finite checks of the rectangle mixture, heat estimates and exponent arithmetic."""
from fractions import Fraction as F
from math import exp, sqrt
import json
def heat(t):
    # Continuous time kernel via Poisson mixture of ordinary nearest-neighbor walks.
    weight = exp(-2*t)
    p = {0:1.}
    result = {}
    for j in range(320):
        q={}
        for k,v in p.items():
            result[k]=result.get(k,0.)+weight*v
            for l in (k-1,k+1):
                q[l]=q.get(l,0.)+v/2
        p=q
        weight*=2*t/(j+1)
    return result
times=[0.,0.125,0.5,1.,3.,12.,25.]
for t in times:
    p=heat(t)
    w=[(2*l+1)*(p[l]-p.get(l+1,0.)) for l in range(320)]
    assert min(w)>-1e-14 and abs(sum(w)-1)<1e-12
    assert abs(sum(v/(2*l+1) for l,v in enumerate(w))-p[0])<1e-13
    assert abs(sum(v*(2*l+1)**2 for l,v in enumerate(w))-(1+24*t))<1e-9
    assert max(abs(sum(w[l]/(2*l+1) for l in range(k,320))-p[k]) for k in range(50))<1e-13
    assert abs(sum(abs(p.get(l+1,0.)-p.get(l,0.)) for l in range(-320,320))-2*p[0])<1e-12
    assert abs(sum(abs(l)*abs(p.get(l+1,0.)-p.get(l,0.)) for l in range(-320,320))-1)<1e-11
    cost=sum(x*y*sqrt(m+n)/(m*n) for i,x in enumerate(w[:110]) for j,y in enumerate(w[:110]) for m,n in [(2*i+1,2*j+1)])
    assert cost<=2*p[0]**1.5+1e-12
r=F(1,7)
s=2*r
assert 3*s<1 and s<F(1,3)
p=F(1,2)+3*r/2
assert p==1-2*r and 2*p==F(10,7)
assert p/2>F(1,4)
print(json.dumps(dict(heat_times=times, walk_terms=320, balance=str(r),energy_exponent=str(2*p),box_exponent=str(p/2),time_exponent=str(p))))
