"""Finite checks in the physical three-state basis and the independent charge basis."""
import numpy as np
from scipy.special import jv, airy
from itertools import product
import json

def norm_comm(U,V,energy,t,p):
    a=U*np.exp(1j*t*(energy[:,None]-energy[None,:]))
    k=a@V-V@a
    return np.sqrt(p)@(abs(k)**2)@np.sqrt(p)

def finite(L):
    # Particle count only. Do not block diagonalize by the ordered colour sequence.
    x,y=L-2,1
    blocks=[]
    ts=(.24,1.09,2.63)
    for N in range(L+1):
        w=[v for v in product((0,1,-1),repeat=L) if sum(map(abs,v))==N]
        lookup={v:i for i,v in enumerate(w)}
        H=2*N*np.eye(len(w))
        for i,v in enumerate(w):
            for j in range(L-1):
                if (v[j]==0)!=(v[j+1]==0):
                    u=v[:j]+(v[j+1],v[j])+v[j+2:]
                    H[lookup[u],i]=-1
        e,Q=np.linalg.eigh(H)
        S=np.asarray(w)
        ops=[Q.T@(a[:,None]*Q) for a in (S[:,x],S[:,y],abs(S[:,x]),abs(S[:,y]))]
        blocks.append((e,ops))
    eps,V=np.linalg.eigh(2*np.eye(L)-np.eye(L,k=1)-np.eye(L,k=-1))
    err=0.; lowest=1.e50
    for T in (.4,1.,2.5):
        Z=sum(np.exp(-e/T).sum() for e,_ in blocks)
        f=2/(2+np.exp(eps/T))
        assert np.isclose(Z,np.prod(1+2*np.exp(-eps/T)),rtol=1.e-12)
        g=np.sqrt(f*(1-f))
        for t in ts:
            results=np.zeros(2)
            for e,ops in blocks:
                p=np.exp(-e/T)/Z
                for j in range(2):results[j]+=norm_comm(*ops[2*j:2*j+2],e,t,p)
            S,C=results
            a=V[x]*np.exp(1j*t*eps)
            P=np.outer(a,a.conj());Q=np.outer(V[y],V[y])
            D=P@Q-Q@P
            expected=abs(f@np.diag(D))**2+g@(abs(D)**2)@g
            p=abs(a@V[y])**2
            err=max(err,abs(C-expected),abs(np.sum(abs(D)**2)-2*p*(1-p)))
            assert C+2e-12>=2*min(g)**2*p*(1-p)
            assert S>0
            lowest=min(lowest,S/C)
    assert err<2e-12
    return dict(sites=L,dimension=3**L,cases=len(ts)*3,max_absolute_error=float(err),
                min_observed_spin_to_density=round(float(lowest),9))

if __name__=='__main__':
    lengths=[]
    for T in (.04,.01,.0025,.000625):
        k=abs(np.arccos(1-T*(np.log(2)+1j*np.pi)/2).imag)
        lengths.append(dict(T=T,xi=round(1/(2*k),9),T_xi=round(T/(2*k),9)))
    limit=float(2**(1/3)*airy(0)[0])
    wave=[(m,round(float(m**(1/3)*jv(m,m)),10)) for m in (10,100,1000,10000)]
    assert abs(wave[-1][1]-limit)<1e-6
    print(json.dumps(dict(physical_checks=[finite(L) for L in (4,5,6)],thermal_lengths=lengths,
                          scaled_Bessel=wave,limit=round(limit,10)),indent=2))
