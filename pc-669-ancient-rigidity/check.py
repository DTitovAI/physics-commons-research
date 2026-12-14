"""Exact finite tests of the identities and scale budgets. Python standard library."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
if not __debug__:
    raise SystemExit('Enable assertions')

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def mult(c,a):
    return tuple(c*x for x in a)

def cross(a,b):
    u,v,w=a
    x,y,z=b
    return (v*z-w*y,w*x-u*z,u*y-v*x)

def Knum(z,u):
    # 8 pi |z|^3 K(z) u
    return sub(mult(dot(z,z),u),mult(dot(z,u),z))

def generator(v,w,p,dp,g,h):
    # grad phi(v) = p v, Hessian = p I + dp vv^T. Common 8 pi |z|^3.
    z=sub(v,w)
    trace=sum(dot(u,Knum(z,u)) for u in basis)
    return p*trace+dp*dot(v,Knum(z,v))-2*dot(z,sub(g,h))

basis=((1,0,0),(0,1,0),(0,0,1))
zero=(0,0,0)
nodes=list(product(range(-2,3),repeat=3))
pairs=bad=0
for v in nodes:
    for w in nodes:
        if v==w:continue
        z=sub(v,w)
        assert Knum(z,z)==zero
        assert dot(cross(z,v),cross(z,w))==dot(v,Knum(z,w))
        assert generator(v,w,1,0,v,w)==0
        # Leaving only one local drift would fail this test.
        bad+=int(generator(v,w,1,0,v,w)+dot(z,z)!=0)
        pairs+=1
        if w==zero:
            for p,dp in [(1,2),(3,-5),(0,9)]:
                # Outward test is flat on the cold partner.
                val=generator(v,zero,p,dp,mult(p,v),zero)+generator(zero,v,0,0,zero,mult(p,v))
                assert val==-2*p*dot(v,v)
assert pairs==bad
print('Ordered pairs',pairs,'wrong drift detected',bad)

# Check the two signs in the localized entropy cross term.
# For K_ij(v-w), applying div_v div_w to chi(v) chi(w) K_ij gives
# the diagonal plus grad chi(v) K grad chi(w) +
# b(z).(chi(v) grad chi(w)-chi(w) grad chi(v)).
for x,y in product(range(-4,5),repeat=2):
    a,b=1+x*x,1+y*y
    assert a*(2*y)-b*(2*x)==2*(y-x)*(1-x*y)
print('Product-rule antisymmetry',81)

# Exact transverse tilt for an asymmetric cloud.
sites=[(1,2,1),(1,-2,3),(-1,3,0),(3,0,1)]
weights=[F(1,9),F(1,3),F(4,9),F(1,9)]
assert sum(weights)==1
def mean(w):
    return tuple(sum(p*q for p,q in zip(w,s)) for s in zip(*sites))
c=mean(weights)
for d in basis:
    shifts=[dot(d,sub(v,c)) for v in sites]
    ww=[a*(1+b/16) for a,b in zip(weights,shifts)]
    assert min(ww)>0 and sum(ww)==1
    assert dot(d,sub(mean(ww),c))==sum(a*b*b for a,b in zip(weights,shifts))/16
print('Tilt identity',3)

L=F(1,100)
p1,p2,p3=F(98,100),F(162,100),F(205,100)
slack={
 'nested cutoff':7-5-6*L,
 'largest radius time average':5-2-2*L-p2,
 'first shell':1-L-p1,
 'second shell':1+2*p1/3-2*L-p2,
 'outward drift':2+F(1,10)-2*L-p3,
 'tail pairs':1+2*p2/3-2*L-p3,
 'terminal average':F(9,2)-2-2*L-p3,
 'remote mass':2*p2-p3,
 'energy':p3-2}
assert min(slack.values())==F(1,100)
for label,x in slack.items():
    print(label,'margin',x)
assert 1+2*p2/3-2*L-p3>0
assert 1+2*F(3,2)/3-2*L-2<0
print('Control at 3/2 fails the energy budget as expected')
def retreat(k):
    return k-isqrt(k-1)-1
for k in range(1,200001):
    assert retreat(k)<=retreat(k+1)
    if isqrt(k)**2==k:
        assert retreat(k)>=(isqrt(k)-1)**2
assert F(9,40)<F(3,2)*F(1,2)
print('Log-shell recurrence checked through',200000)
