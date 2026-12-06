"""Independent finite checks of the spin-ring and Gaussian identities in proof.md."""
from itertools import combinations
from math import pi
import numpy as np
import json

def spin_check(L,N):
    # Construct the nearest-neighbour spin hopping directly with a periodic seam.
    sites=list(combinations(range(L),N))
    loc={s:i for i,s in enumerate(sites)}
    H=np.zeros((len(sites),len(sites)),complex)
    for i,occ in enumerate(sites):
        for j in occ:
            k=(j+1)%L
            if k in occ:continue
            u=loc[tuple(sorted(set(occ)-{j}|{k}))]
            H[u,i]=-np.exp(1j);H[i,u]=H[u,i].conjugate()
    k=(2*pi*np.arange(L)+(pi if N%2==0 else 0))/L
    F=np.exp(1j*np.outer(np.arange(L),k))/np.sqrt(L)
    eps=-2*np.cos(k-1)
    wedge=np.asarray([[np.linalg.det(F[np.ix_(u,v)]) for v in sites] for u in sites])
    many=np.asarray([eps[list(v)].sum() for v in sites])
    err=np.max(abs(H@wedge-wedge*many))
    assert err<5e-13 and np.min(np.diff(np.sort(many)))>1.e-10
    region=[0,1,3]
    p=F[region].conj().T@F[region]
    measured=np.asarray([(len(set(u)&set(region))-N*len(region)/L)**2 for u in sites])
    direct=measured@(abs(wedge)**2)
    pred=np.asarray([sum(abs(p[i,j])**2 for i in u for j in set(range(L))-set(u)) for u in sites])
    diff=np.max(abs(direct-pred))
    assert diff<5.e-13
    return dict(L=L,N=N,states=len(sites),spin_eigen_error=float(err),measurement_error=float(diff))

def block_check(b):
    a=1/(8*b)
    u=np.exp(1j*(1+pi/2)*np.arange(b))
    D=a*np.outer(u,u.conj())
    worst=0.
    for k in range(1,b+1):
        masks=list(combinations(range(b),k))
        for i in masks:
            for j in masks:
                value=sum(np.linalg.det((np.eye(b)/2+s*D)[np.ix_(i,j)]) for s in (-1,1))/2
                worst=max(worst,abs(value-(i==j)*2.**(-k)))
    assert worst<1e-13
    return float(worst)

def rounding(L,b):
    a=1/(8*b)
    d=np.arange(b)
    r=L//8
    q=r/L;m=L-r
    k=2*pi*np.arange(m)/m
    row=[]
    for s in (-1,1):
        f=.5+s*a*(1+2*np.cos(np.outer(k-1-pi/2,d[1:])).sum(1))
        g=(f-q)/(1-q);assert np.min(g)>=0 and np.max(g)<=1
        occ=np.diff(np.floor(np.r_[0,np.cumsum(g)])).astype(int)
        if (occ.sum()+r)%2:occ[0]^=1
        assert np.all((occ==0)|(occ==1))
        N=int(r+sum(occ))
        energy=-2*np.cos(k-1)@occ
        avg=(m-d)*(np.exp(1j*np.outer(d,k))@occ)/m/L
        avg[0]+=q
        target=(d==0)/2+s*a*np.exp(1j*d*(1+pi/2))
        err=max(abs(avg-target))
        assert err*L<2+8*pi*b and abs(energy)<35
        row.append(dict(sign=s,number=N,density=round(N/L,7),cut_energy=round(float(energy),7),max_entry_error=round(float(err),8)))
    return dict(L=L,block=b,branches=row)

if __name__=='__main__':
    print(json.dumps(dict(physical_sectors=[spin_check(L,N) for L in [5,7] for N in range(1,L)],
         max_minor_error=max(block_check(b) for b in range(1,7)),
         rounding=[rounding(L,4) for L in [127,509,2039,8191,32749]]),indent=2))
