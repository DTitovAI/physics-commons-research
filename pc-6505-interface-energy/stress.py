"""Independent normal resolvent, phase space, shell and fixed-count tests."""
from check import step
from fractions import Fraction as F
from math import cos,pi
from cmath import sqrt as csqrt
from itertools import product

def arcsine(f,m=8192):
    return sum(f((1+cos(pi*(i+.5)/m))/2) for i in range(m))/m

for a,b in [(2,1),(1,0),(2,-.7),(1,-8),(1,1),(-1,-2)]:
    avg=arcsine(lambda s: max(a*s+b*(1-s),0)**2)
    val=(max(a,0)**2+max(b,0)**2-2*avg)/(8*pi)
    assert abs(val-step(a,b))<1e-10
    if a>0 and a!=b:
        assert val>0
    for z in (-4+.2j,-.01+.1j,1-1j):
        r,t=(csqrt(2*(-p-z)) for p in (a,b))
        refl=(r-t)/(r+t)
        diag=refl*(1/(2*r*r)-1/(2*t*t))
        rhs=arcsine(lambda s:.5/(-a*s-b*(1-s)-z))-.25/(-a-z)-.25/(-b-z)
        assert abs(diag-rhs)<1e-11
        if a!=b:
            assert abs(refl/(2*r*r)-rhs)>1e-6
print("two normal half-lines, both signs, one-sided omission detected")

# Evaluate the hydrogen defect exactly when Z=sqrt(2), h inverse integral.
for k in (2,10,103,1000):
    h=F(1,k)
    trace=2*h**3*sum(m*m-k*k for m in range(1,k+1))
    assert (trace+F(4,3))/h==1+h/3
print("two-spin-state hydrogen defect and first remainder verified")

# Mass-preserving rounding. Check every marginal and mixed second moment.
def rnd(x):
    fr=[j for j,t in enumerate(x) if 0<t<1]
    if not fr:
        yield F(1),x
        return
    i,j=fr[:2]
    u=min(1-x[i],x[j])
    v=min(x[i],1-x[j])
    for d,p in ((u,v/(u+v)),(-v,u/(u+v))):
        y=list(x)
        y[i]+=d
        y[j]-=d
        for w,z in rnd(y):
            yield p*w,z
x=[F(k,13) for k in (1,3,8,9,5,7,6)]
law=list(rnd(x))
assert sum(w for w,z in law)==1
assert all(sum(z)==sum(x)==3 for w,z in law)
for i,j in product(range(len(x)),repeat=2):
    assert sum(w*z[i] for w,z in law)==x[i]
    if i!=j:
        assert sum(w*z[i]*z[j] for w,z in law)<=x[i]*x[j]
print("integer counts, marginals, negative pair correlations verified")

# Check the powers in the localization estimate for a ball scale r.
# f=r^-p, number of balls proportional to r^-q.
for p,q in ((F(1,2),0),(0,2)):
    tr=F(9,5)-p*F(19,5)-q
    den=(3-q)*F(5,6)-F(9,10)-p*F(21,10)
    scale=2 if p else 1
    assert F(6,5)+scale*tr==1
    assert F(9,10)+min(0,scale*den)>=F(5,6)
    print("trace and density shell powers",tr,den)
