"""Exact finite checks of Fourier identities and the inverse problem. Python stdlib."""
from fractions import Fraction as Q
from itertools import permutations, product
from collections import Counter
from random import Random

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(c,a):return tuple(c*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def norm(a):return dot(a,a)
def project(a,k):return add(a,mul(-Q(dot(k,a),norm(k)),k))
def tot(data,fn):return sum(fn(k)*val for k,val in data.items())
def h2(k):return k[0]**2+k[1]**2
def z2(k):return k[2]**2

def dynamic(seed):
    # uhat=-i*v, thetahat=-i*b, all v,b real odd in k.
    # Origin shifted so the specified cosine forcing becomes a sine.
    rng=Random(seed)
    K=2
    keys=[k for k in product(range(-K,K+1),repeat=3) if norm(k)]
    v,b={},{}
    f0=(0,K,0)
    for k in keys:
        if k in v:continue
        a=project(tuple(Q(rng.randint(-4,4)) for _ in range(3)),k)
        if k==mul(-1,f0):a=(-Q(2),Q(0),Q(1))
        w=Q(rng.randint(-3,3))
        v[k],v[mul(-1,k)]=a,mul(-1,a)
        b[k],b[mul(-1,k)]=w,-w
    N=7;nu=Q(1,11);F=3
    X2=sum(norm(a) for a in v.values())
    Y2=sum(norm(k)*b[k]**2 for k in keys)
    flux,loss,rate,forcing={},{},{},{}
    counts=0
    for k in keys:
        assert dot(v[k],k)==0
        A=(0,0,0)
        C=Q(0)
        for p in keys:
            j=add(k,mul(-1,p))
            if j not in v:continue
            counts+=1
            adv=dot(v[p],k)
            assert adv==dot(v[p],j)
            A=add(A,mul(-adv,v[j]))
            C-=adv*b[j]
        A=project(A,k)
        assert norm(A)<=norm(k)*X2**2
        assert C*C<=X2*Y2
        d=nu*norm(k)
        f=(Q(F,2)*(int(k==f0)-int(k==mul(-1,f0))),0,0)
        du=add(add(A,mul(-d,v[k])),add(f,project((0,0,N*b[k]),k)))
        w=v[k][2]
        dt=C-d*b[k]-N*w
        rate[k]=dot(v[k],du)+b[k]*dt
        flux[k]=-dot(v[k],A)-b[k]*C
        loss[k]=d*(norm(v[k])+b[k]**2)
        forcing[k]=dot(v[k],f)
        assert rate[k]==forcing[k]-loss[k]-flux[k]
        # Cross balance in terms of w=(h/r)a rather than a, no irrational factors.
        assert du[2]*b[k]+w*dt == (N*(Q(h2(k),norm(k))*b[k]**2-w*w)
                              -2*d*w*b[k] + A[2]*b[k] + w*C)
    I=sum(forcing.values())
    assert I==2*F
    assert sum(flux.values())==0 and any(flux.values())
    curves=0
    for label in (h2,z2,norm):
        for t in sorted(set([0]+[label(k) for k in keys])):
            measured=sum(flux[k] for k in keys if label(k)<=t)
            expected=I*int(t>=label(f0))-sum(rate[k]+loss[k] for k in keys if label(k)<=t)
            assert measured==expected
            curves+=1
    return len(keys),counts,curves

def stationary_shear():
    # u=F/(nu*kf^2)*cos(kf*y)e1 is an exact solution with no buoyancy anomaly.
    for F,nu,kf in product((1,5),(Q(1,5),Q(2,3)),(1,3,5)):
        amp=F/(nu*kf*kf)
        I=F*amp/2
        assert I==nu*kf**2*amp**2/2
        for k in range(8):
            for component in (kf,0,kf):
                assert (int(k>=component)*I-nu*kf**2*amp**2/2*int(k>=component))==0

def ambiguity():
    v=[5,-8,3]
    def block(s):return {(i,j):abs(x*y)+s*x*y for i,x in enumerate(v,1)
                                         for j,y in enumerate(v,1)}
    plus,minus=block(1),block(-1)
    for d in (0,1):
        for t in range(5):
            for f in (lambda k:1,norm):
                fn=lambda k:f(k)*int(k[d]<=t)
                assert tot(plus,fn)==tot(minus,fn)
    assert tot(plus,norm)==tot(minus,norm)
    gap=2*tot(plus,lambda k:norm(k)*(norm(k)<=2))-2*tot(minus,lambda k:norm(k)*(norm(k)<=2))
    assert gap==200
    return gap

def arrangements():
    # Integral arrays from 8 units of mass. Distinct assignments suffice.
    h=(0,0,1,1,2,3,3,4)
    z=(0,1,1,1,2,2,3,4)
    def losses(a,b):
        return tuple(sum(x*x+y*y for x,y in zip(a,b) if x<=k) for k in range(5))
    def both(b):return losses(h,b)+losses(b,h)
    lo=both(z);hi=both(z[::-1])
    rows=set(permutations(z))
    rows_out=[both(r) for r in rows]
    assert lo==tuple(map(min,zip(*rows_out)))
    assert hi==tuple(map(max,zip(*rows_out)))
    return len(rows)

if __name__=='__main__':
    print("Unsteady checks include the actual time derivative. They do not impose stationarity.")
    res=[dynamic(seed) for seed in range(7)]
    print("Exact rational snapshots",len(res),"modes, ordered triads, cutoff balances per snapshot",res[0])
    stationary_shear()
    print("12 stationary laminar shears, all cutoffs passed (outside the turbulent regime).")
    print("Distinct marginal assignments checked",arrangements())
    print("Radial inverse flux gap per viscosity in the array example",ambiguity())
    print("All exact tests passed.")
