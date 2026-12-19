"""Independent finite-temperature O(4) tests on the square and the two-column graph."""
import numpy as np
def direct(N,K,length):
    th=np.arange(1,N+1)*np.pi/(N+1)
    x=np.cos(th)
    w=2*np.sin(th)**2/(N+1)
    z=K*np.sqrt(2+2*x)
    B=np.exp(z[:,None]*x[None,:]-2*K)
    j=B @ w
    tip=((B @ (w*x))/np.maximum(j,1e-140))**2
    m=w*j*j
    m=m/m.sum()
    fluct=tip-m @ tip
    sq=m @ (fluct*(x-m @ x))
    q=np.arange(1,N//2+1)
    T=np.sin(th[:,None]*q)/(np.sin(th)[:,None]*q)
    b=m @ T
    h=(m*fluct) @ T
    a=(w*np.exp(K*(x-1))) @ T
    W=q*q*(a/a[0])**(2*length)
    s=W @ (b*b)
    cc=(W @ (h*h))/s-((W @ (h*b))/s)**2
    return np.array([sq*K**3/(9/16),cc*K**4*128*(2*length+2)**2/27])
for K in [15,45,135,240]:
    r=direct(320,K,2)
    u=direct(420,K,2)
    assert np.max(abs(r-u))<1e-6
    print('K',K,'O(4) square, two-column / prediction:',*r)
    if K==240: assert max(abs(r-1))<.02

# Interaction x--z, isolated y, even powers p on xy and q on yz.
# On S^3 the zonal harmonics are sin((h+1)t)/((h+1)sin t).
def rank_one(K,N):
    p,q=2*K,K*K
    th=np.arange(1,N+1)*np.pi/(N+1)
    x=np.cos(th)
    w=2*np.sin(th)**2/(N+1)
    mass=w*np.exp(K*(x-1))
    mass/=sum(mass)
    val=0.
    fp=fq=1.
    for h in range(0,min(p,q)+1,2):
        g=mass @ (np.sin((h+1)*th)/((h+1)*np.sin(th)))
        val+=(h+1)**2*fp*fq*g
        fp*=(p-h)/(p+h+4)
        fq*=(q-h)/(q+h+4)
    pred=(K*p*q/(K*p+K*q+p*q))**1.5/(2**1.5/np.sqrt(np.pi))
    return val/pred
for K in (10,40,160,480):
    r=rank_one(K,1200)
    assert abs(r-rank_one(K,1450))<1e-8
    print('K',K,'rank deficit ratio / prediction',float(r))
assert abs(r-1)<.01

from math import comb, factorial
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
@lru_cache(None)
def moment(k):
    if k%2:return F(0)
    j=k//2
    return F(comb(k,j),4**j*(j+1))
# Three pairs on a path. Different combinations at the two central incidences.
@lru_cache(None)
def local(k,labels):
    poly=[F(1)]
    for A,B,n in labels:
        for _ in range(n):
            poly=[A*i+B*j for i,j in zip(poly+[F(0)],[F(0)]+poly)]
    return sum(c*moment(k+j) for j,c in enumerate(poly))
def Z(p,limit):
    val=F(0)
    for a,b in product(range(limit+1),repeat=2):
        val+=moment(2*a)*moment(2*b)*local(p[0],((2,2,a),))*local(
            p[1],((5,4,a),(10,6,b)))*local(p[2],((5,4,b),))/(
                factorial(2*a)*factorial(2*b)*4**(a+b))
    return val
for N in (1,3,6):
    p,q=(3,2,1),(1,3,2)
    z=Z((0,0,0),N)
    cov=Z(tuple(i+j for i,j in zip(p,q)),N)/z-Z(p,N)*Z(q,N)/z**2
    assert cov>0
    print('label cutoff',N,'rational covariance (decimal display)',float(cov))
