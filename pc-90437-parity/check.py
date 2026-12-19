"""Exact constant certificate, then optional numerical regressions with NumPy."""
from fractions import Fraction as Q
from math import comb
import sys

def certificate():
    # log 2 = 2 atanh(1/3)
    lo, hi=Q(693,1000), Q(694,1000)
    s=sum(2*Q(1,3)**(2*j+1)/(2*j+1) for j in range(5))
    assert lo<s and s+2*Q(1,3)**11/(11*(1-Q(1,9)))<hi
    w,v,u=Q(29,50),Q(8,25),Q(3,4)
    for j in range(4):
        assert w*(j==0)+v*(1-u*u)*u**(2*j)<1/(hi*(2*j+1)*(2*j+2))
    assert Q(56,90)>u*u
    c=[1/(lo*(2*j+1)*(2*j+2)) for j in range(8)]
    c.append(1-sum(c))
    assert all(t>0 for t in c)
    d=[4*y-3*x for x,y in zip([0]+c,c+[0])]
    h=[sum(d[j]*comb(i,j)/comb(16,j) for j in range(min(i,9)+1)) for i in range(17)]
    b=[4-Q(3*i,16) for i in range(17)]
    z,i,j=min((w*b[i]*b[j]+v-Q(22,25)*h[i]*h[j],i,j)
              for i in range(17) for j in range(17))
    assert z>0
    print("Exact rational certificate: log bounds, quadrature, 289 coefficients passed")
    print("Least coefficient and first minimizing indices:",z,i,j)
    # Optional simple sufficient condition for the sharp conjecture.
    a=Q(16,25)
    H=sum(y*a**i for i,y in enumerate(c))
    assert H*H < 1/(2*hi)
    print("Weak-signal test (relative operator norm <= 4/5): passed")
certificate()
if '--rational' in sys.argv:
    sys.exit(0)

import numpy as np
np.seterr(all="ignore")
from itertools import product
rng=np.random.default_rng(90437)
kron=np.kron
def entropy(x):
    p=np.linalg.eigvalsh(x)
    assert p[0]>-1e-11
    p=p[p>0]
    return -sum(p*np.log2(p))
def phi(C):
    s,d=C
    return entropy(s)-(entropy(s+d)+entropy(s-d))/2
def gen(n,r):
    def rho():
        z=rng.normal(size=(n,r))+1j*rng.normal(size=(n,r))
        z=z@z.conj().T
        return z/z.trace()
    a,b=rho(),rho()
    return ((a+b)/2,(a-b)/2)
def split(A,D,d):
    p,v=np.linalg.eigh(A)
    assert min(p)>0
    R=v.conj().T@D@v
    return np.sum(abs(R)**2/(((1+d)*p[:,None]+(1-d)*p[None,:])/2))
def metric(A,D):
    p,v=np.linalg.eigh(A)
    assert min(p)>0
    R=v.conj().T@D@v
    x,y=p[:,None],p[None,:]
    L=x-y
    q=2/(x+y)
    mask=abs(L)>1e-8*(x+y)
    q[mask]=np.log((x/y)[mask])/L[mask]
    return np.sum(abs(R)**2*q)
def F(C,t):
    a,d=C
    return (1-t*t)*sum(metric(a+e*t*d,d) for e in [-1,1])/2
def f(C,t,u):
    a,d=C
    return (1-t*t)*sum(split(a+e*t*d,d,u) for e in [-1,1])/2
def parity(C,J):
    return tuple(kron(a,b) for a,b in zip(C,J))
def bec(e):
    a=np.diag([1-e,0.,e])
    b=np.diag([0.,1-e,e])
    return (a+b)/2,(a-b)/2
def dual(C):
    a,d=C
    def root(h):
        p,v=np.linalg.eigh(h)
        return (v*np.sqrt(np.maximum(0,p)))@v.conj().T
    r,s=root(a+d),root(a-d)
    q=np.zeros_like(r)
    return (np.block([[r@r,q],[q,s@s]])/2,np.block([[q,r@s],[s@r,q]])/2)
def gap(A,B):
    return phi(parity(A,B))-phi(A)*phi(B)

for u,v in product([0,.2,.35,.5,.75,.9,1],repeat=2):
    assert abs(gap(bec(u),bec(v)))<1e-12
print("49 erasure saturation tests passed")

# Independent quadrature of the common split, with well-conditioned states.
nodes,weights=np.polynomial.legendre.leggauss(64)
err=0.
margins=[]
for i in range(24):
    def mix(n):
        a,d=gen(n,n)
        return .6*a+.4*np.eye(n)/n,.6*d
    A,B=mix(2+i%3),mix(2+i%2)
    C=parity(A,B)
    for t in (0,.45,.9):
        integral=sum(w*f(A,t,(x+1)/2)*f(B,t,(x+1)/2)/2 for x,w in zip(nodes,weights))
        s=F(C,t*t)-integral
        assert np.isfinite([s,integral]).all()
        assert s>=-1e-10 and integral>=F(A,t)*F(B,t)-1e-10
        if t==0:err=max(err,abs(s))
        else:margins.append(s)
assert err<1e-10
print("Common split at zero, largest error %.3g; least positive-bias slack %.3g"%(err,min(margins)))

dualgap=0.
ratios=[]
sharp=0
for n,m in product((2,3,4),(2,3,4)):
    for rep in range(16):
        A,B=gen(n,[1,n-1,n,n+2][rep%4]),gen(m,[m,1,m-1,m+1][rep%4])
        I,J,K=phi(A),phi(B),phi(parity(A,B))
        assert np.isfinite([I,J,K,gap(dual(A),dual(B))]).all()
        ratios.append(K/(I*J))
        assert K>=.88*I*J-1e-10 and K>=I*J-.12*min(I*J,(1-I)*(1-J))-1e-10
        dualgap=max(dualgap,abs(K-I*J-gap(dual(A),dual(B))))
        if rep%4==3:
            if I*J<=F(A,0)*F(B,0)/(2*np.log(2)):
                sharp+=1
                assert K>=I*J-1e-10
assert dualgap<1e-10
print("144 spectral tests, least observed ratio %.8f, largest duality error %.3g"%(min(ratios),dualgap))
print("Instances satisfying sharper test among 36 nonsingular checks:",sharp)

# Mere substitution of product bias does not suffice, even classically.
# Uniform scalar spectral law at a=1/2 times a perfectly informative channel.
# (1-t)/(1-a*t) is strictly below (1-t^2)/(1-a*t^2) for 0<t<1.
t=Q(1,2);a=Q(1,2)
assert (1-t)/(1-a*t)<(1-t*t)/(1-a*t*t)
print("Control for the lost bias passed. These numerical checks are not a proof.")
