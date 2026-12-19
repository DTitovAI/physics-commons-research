"""Extract a spectator exchange coefficient independently by discrete Fourier averaging."""
from itertools import permutations
from math import sqrt,pi
import numpy as np
from stress import inputs,out,N,p,s,norms
rng=np.random.default_rng(930006)
def extra(k):
    m=6+k
    anc=(2,3)+tuple(range(6,m))
    base=np.eye(m,dtype=complex)
    base[:6,:6]=N[:6,:6]
    # Compare at t=0. Use normalized repeated rows and all the idle tests.
    weights=np.array([5/12,1/4,s/24,-s/24,1/4,-1/24,-1/12,1/24])
    labels=[(0,0),(1,1),(1,2),(2,3),(2,4),(3,5),(3,6),(3,7)]
    ids=np.array([[[m*i+j for i,j in zip(r,inputs[l]+anc)] for r in permutations(out[h]+anc)] for l,h in labels])
    def f(A):
        return (weights/np.array([norms[j] for _,j in labels]))@A.ravel()[ids].prod(axis=2).sum(axis=1)
    g=np.diag([1/3,1/3,1.,1.,2/3,2/3])
    g[:2,2:4]=[[-1/12,-s/3],[s/3,-1/12]]
    g[2:4,:2]=g[:2,2:4].T
    Z=rng.normal(size=(6,k))+1j*rng.normal(size=(6,k))
    H=rng.normal(size=(k,k))+1j*rng.normal(size=(k,k))
    H=H-H.conj().T
    H-=np.diag(np.diag(H))
    den=np.sqrt(2*np.linalg.norm(Z)**2+np.linalg.norm(H)**2)
    Z/=den
    H/=den
    X=np.block([[np.zeros((6,6)),Z],[-Z.conj().T,H]])
    phases=np.exp(2j*pi*np.arange(12)/12)
    c2=np.mean([f(base+z*base@X)/z**2 for z in phases])
    expected=-p*(np.trace(Z.conj().T@g@Z)+np.linalg.norm(H)**2/2)
    wrong=weights.copy()
    weights[[5,7]]*=s
    miss=abs(np.mean([f(base+z*base@X)/z**2 for z in phases])-expected)
    weights[:]=wrong
    assert miss>1.e-7
    print('error with omitted repeated-row factor %.3g'%miss)
    assert abs(c2-expected)<5.e-13 and abs(f(base)-p)<5.e-13
    print('extra photons',k,'coefficient %.12g'%c2.real,'absolute discrepancy %.3g'%abs(c2-expected))
for k in (1,2,3):
    extra(k)
