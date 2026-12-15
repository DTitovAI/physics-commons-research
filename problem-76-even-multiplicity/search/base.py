from collections import Counter
from itertools import combinations,product,permutations
import numpy as np,sys
def cyc(m):
    k=m//2
    c=Counter()
    for i in range(m):
        for a in (0,1):c[sum(1<<((i+j)%m) for j in range(k+a))]+=2*a-1
    c[(1<<m)-1]-=1
    return c
def extra(c,x,y,z,d):
    c=c.copy()
    for j in range(8):
        s=d|(x if j&1 else 0)|(y if j&2 else 0)|(z if j&4 else 0)
        if s:c[s]+=(-1)**j.bit_count()
    return Counter({k:v for k,v in c.items() if v})
def describe(c):
    return ' '.join((('+' if v>0 else '-')+(str(abs(v)) if abs(v)>1 else '')+''.join(chr(i+65) for i in range(k.bit_length()) if k>>i&1)) for k,v in c.items())
def pattern(c,N):
    return sorted(tuple(sorted((s.bit_count(), N+1-s.bit_count())))[0]*v for s,v in c.items())
def face(c):
    return [s for s,v in c.items() for _ in range(v)],[s for s,v in c.items() for _ in range(-v)]
def terms(n):
    return ((np.arange(1,1<<n)[:,None]>>np.arange(n+1))&1).astype(np.int16)
def rows(n,w,ms=None):
    if ms is None:ms=terms(n)
    v=w@ms.T
    return np.minimum(v,w.sum(axis=1)[:,None]-v)
def pool(n,b=3):
    w=np.indices((b+1,)*(n+1),dtype=np.int16).reshape(n+1,-1).T
    w=w[(2*w.max(axis=1)<=w.sum(axis=1))&(np.gcd.reduce(w,axis=1)==1)]
    return w[np.argsort(w.sum(axis=1),kind='stable')]
def dim(r):
    return (np.linalg.eigvalsh(r.T.astype('d')@r)>1e-6).sum()
def judge(n,c,w,r):
    y=r[:,np.array(list(c))-1]@np.array(list(c.values()))
    if min(y)<0: return 'fail', w[y.argmin()]
    return 'pass',np.count_nonzero(y==0),int(dim(r[y==0])),int(dim(r[(y==0)&(w.sum(axis=1)%2==1)]))
def new(n):
    m=n-1
    for i in range(1,m//2+1):
        for j in range(i+1,m):
            if j-i<=m//2 and m-j<=m//2:
                yield (i,j),extra(cyc(m),1,1<<i,1<<m,1<<j)
if __name__=='__main__':
    for n in (6,8):
        w=pool(n,3 if n==6 else 2)
        r=rows(n,w)
        for who,c in new(n):
            print(n,who,describe(c),judge(n,c,w,r))
def family(n):
    m=n-1;k=m//2
    return extra(cyc(m),1<<k,1<<(2*k),1<<(m),(1<<k)-1)
def labels(n,side):
    return [sum(1<<j for j,s in enumerate(side) if s>>i&1) for i in range(n+1)]
def show(n,c):
    sides=face(c)
    for i in range(n+1):
        print(chr(65+i) if i<n else 'O',*(format(labels(n,s)[i],'0%db'%len(s))[::-1] for s in sides))
def delta(n,c):
    q=[0]*(1<<n)
    for s,a in c.items():q[s]=a
    for i in range(n):
        for j in range(1<<n):
            if not j>>i&1:q[j]+=q[j|1<<i]
    return [i for i,z in enumerate(q) if z and i]
