"""Exact Haar sums in a 2D test. The dynamical group is Z/6, K = 2Z/6."""
import itertools,json
from collections import defaultdict
from fractions import Fraction as Q
from math import prod
L=6
K=(0,2,4)
# 4 by 2 periodic sites, 4 plaquettes per half. Use curvature coordinates.
# The plaquette product is one and all allowed configurations have equal multiplicity.
# Shift the seam to the second half. An even shift preserves all insertions.
def check(w):
    def halves(reverse):
        a,b=defaultdict(int),defaultdict(int)
        for x in itertools.product(range(L),repeat=4):
            wt=prod(w[i] for i in x)
            y=x if not reverse else tuple(-x[i]%L for i in (2,3,0,1))
            f=2+3*(-1)**y[0]-5*(-1)**(y[1]+y[2])+7*(-1)**y[3]
            a[sum(x)%L]+=wt
            b[sum(x)%L]+=f*wt
        return a,b
    a,b=halves(False)
    c,d=halves(True)
    assert all(a[i]==c[-i%L] and b[i]==d[-i%L] for i in range(L))
    def dot(a,b,z):return sum(a[i]*b[(z-i)%L]for i in range(L))
    def avg(a,b):return sum(Q(dot(a,b,z),len(K))for z in K)
    z0=dot(a,c,0)
    z=avg(a,c)
    assert z0/Q(3)<=z<=z0 and z>0
    assert avg(b,c)==avg(a,d)
    assert avg(b,c)**2<=z*avg(b,d)
    assert 0<=avg(b,d)<=dot(b,d,0)
    assert avg(b,d)==sum(Q(sum(b[(i+k)%L]for k in K),3)**2 for i in range(L))
    diff=avg(b,c)/z-Q(dot(b,c,0),z0)
    assert diff!=0 # Equality need not hold at fixed size.
    signed=[dot(b,d,i) for i in K]
    return dict(weight=w,twist_avg_over_periodic=str(z/z0),avg_minus_periodic=str(diff),
                reflected_numerators=signed)
runs=[check(w)for w in [(11,3,2,1,2,3),(1,7,2,5,2,7),(3,2,5,13,5,2)]]
# A single nontrivial twist is not an orthogonal projector.
test=[1,-1,2,-3,-3,1]
assert sum(test[i]*test[(i+2)%L]for i in range(L))<0
# Independent differential test of (14), using the same exact curvature reduction.
import math
def slab(s,deriv):
    wc=(9,3,2,1,2,3)
    wq=(7,2,7,2,7,2)
    score=[math.log(t/u) for u,t in zip(wc,wq)]
    w=[u*math.exp(s*x) for u,x in zip(wc,score)]
    # Flat average has total curvature in K. Group each half by its parity.
    v=[[0.]*5 for _ in range(2)]
    for x in itertools.product(range(6),repeat=4):
        a=prod(w[i] for i in x)
        b=(-1)**x[0]+2*(-1)**x[2]
        g=3*(-1)**(x[0]+x[1])+1
        f=b+s*g
        r=sum(score[i]for i in x)
        row=v[sum(x)%2]
        for k,y in enumerate([1,f,g,r,f*r]):row[k]+=a*y
    Z=sum(a*a for a,b,g,r,h in v)
    m=sum(a*b for a,b,g,r,h in v)/Z
    C=sum((b-m*a)**2 for a,b,g,r,h in v)/Z
    assert C>=0
    if not deriv:return C
    field=2*sum((b-m*a)*g for a,b,g,r,h in v)/Z
    tilt=2*sum((b-m*a)*(h-m*r)-C*a*r for a,b,g,r,h in v)/Z
    return field,tilt
def differential():
    for s in [.13,.43,.71]:
        eps=.00001
        f,t=slab(s,True)
        d=(slab(s+eps,False)-slab(s-eps,False))/(2*eps)
        assert abs(d-f-t)<3e-8
        assert abs(t)>.0001 and abs(f)>.0001
    return 3

print(json.dumps(dict(differential_tests=differential(),half_configurations=6**4,tests=runs),sort_keys=True))
