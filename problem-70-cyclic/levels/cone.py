"""Spectral outer tests. Nonnegative ordered eigenvalues, no numerical tolerances."""
from math import gcd
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
import sys
if not __debug__:raise RuntimeError("Assertions required")
I=tuple(range(9))
def partitions(a=I):
    if not a:
        yield ()
        return
    for j,k in combinations(a[1:],2):
        s=(a[0],j,k)
        for q in partitions(tuple(i for i in a if i not in s)):
            yield (s,)+q
def lin(t):
    x,y,z=t
    c=sorted([-x*y,-x*z,-y*z,x*x,y*y,z*z,x*y,x*z,y*z])
    return tuple(sum(c[:i+1]) for i in I)
def dot(x,a):return sum(b*v for b,v in zip(x,a))
def prim(x,y,s,t):
    a=tuple(s*j-t*i for i,j in zip(x,y))
    g=gcd(*a)
    return tuple(i//g for i in a)
def cut(data,a,bit,equal=False):
    V=[(x,mask,dot(x,a)) for x,mask in data]
    U=[(x,mask|bit) for x,mask,s in V if s==0]
    if not equal: U.extend((x,mask)for x,mask,s in V if s>0)
    left=[v for v in V if v[2]>0]
    right=[v for v in V if v[2]<0]
    for x,M,s in left:
        for y,N,t in right:
            m=M&N
            if any(m&H==m and w!=x and w!=y for w,H in data):continue
            U.append((prim(x,y,s,t),m|bit))
    return U
def spectrum(x):return tuple(sum(x[i:]) for i in I)
def gap(p):
    # sum of within-block squared deviations / (2 d^2) where d is the common mean.
    return (F(81*sum(i*i for i in p),sum(p)**2)-9)/2
@lru_cache(None)
def start(P):
    V=[(tuple(int(j==i)for j in I),511^(1<<i))for i in I]
    if P:
        for j in [1,2]:
            a=tuple(sum(int(l in P[j])-int(l in P[0]) for l in range(i+1)) for i in I)
            V=cut(V,a,1<<(8+j),True)
    return V
def rays(P,tests):
    V=start(P)
    for j,t in enumerate(tests):
        V=cut(V,lin(t),1<<(11+j))
    return [spectrum(x) for x,_ in V]
def find(tests):
    v=set()
    n=0
    where={}
    for P in partitions():
        w=rays(P,tests)
        n+=len(w)
        v.update(w)
        for p in w: where[p]=P
    best=max(v,key=gap)
    print(len(tests),n,len(v),float(gap(best)),gap(best),best,where[best],flush=True)
    return v
def hil(p):
    a,b,c,d,e,f,g,h,i=p
    return [[[2*i,h-a,v-b],[h-a,2*u,e-c],[v-b,e-c,2*d]] for u,v in [(g,f),(f,g)]]
if __name__=='__main__':
    import numpy as np
    T=[(1,1,1),(2,1,0),(3,2,1)]
    while len(T)<20:
        v=find(T)
        p=max(v,key=gap)
        if gap(p)<F(3,4):break
        (w,q)=min([np.linalg.eigh(A)for A in hil(p)],key=lambda a:a[0][0])
        print('min eigenvalue',w[0],flush=True)
        if w[0]>-1e-8:break
        for m in range(1,501):
            r=tuple(sorted(map(int,np.rint(abs(q[:,0])*m)),reverse=True))
            if dot(lin(r),tuple(a-b for a,b in zip(p,p[1:]+(0,))))<0:
                T.append(r)
                print('cut',r,flush=True)
                break
        else:break
    print(T)
