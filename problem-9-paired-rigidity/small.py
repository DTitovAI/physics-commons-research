"""Search a ternary dictionary by direct singleton pruning and small exact field tests."""
from itertools import product,combinations
import numpy as np
def enum(n,r,shift):
    sites=list(product(range(3),repeat=n-int(shift)))
    if shift:sites=[(0,)+a for a in sites]
    ids=np.array([u for u in product(range(2),repeat=n) if sum(u) and (not shift or sum(u)%3==0)])
    ex=ids@np.array(sites).T%3
    p=97
    R=np.array([1,35,61])[ex] # order three mod 97
    assert pow(35,2,p)==61
    F=np.array([1,(-1+3**.5*1j)/2,(-1-3**.5*1j)/2])[ex]
    def combos():
        for idx in combinations(range(1,len(sites)),r-1):
            pts=[sites[0]]+[sites[i] for i in idx]
            if not shift and any(max(a.count(t) for t in range(3))>r-(2 if n==2 else 3) for a in zip(*pts)):continue
            # keep first nonzero row of each permutation class
            if tuple(sorted(pts[1][int(shift):]))!=pts[1][int(shift):]:continue
            yield (0,)+idx
    count=0
    for idx in combos():
        count+=1
        T=R[:,idx].copy()
        for i in range(r):
            nz=np.nonzero(T[i:,i])[0]
            if not len(nz):break
            k=i+nz[0];T[[k,i]]=T[[i,k]]
            T[i+1:]=(T[i+1:]-T[i+1:,i,None]*pow(int(T[i,i]),-1,p)*T[i])%p
        else:continue
        H=np.vstack((F[:,idx],np.ones(r)));b=np.eye(len(H))[-1]
        w=np.linalg.lstsq(H,b,rcond=1.e-10)[0]
        if max(abs(H@w-b))<1.e-7:
            print(n,r,shift,'candidate', [sites[i] for i in idx],w,flush=True)
            return
    print(n,r,shift,'no candidate after',count,flush=True)
if __name__=='__main__':
    enum(3,5,False)
    enum(5,5,True)
