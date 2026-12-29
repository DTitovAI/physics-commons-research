"""Exact certificate for the independent block levels. Python 3.9+ standard library."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from diameter import init, domclip, fastcut, forms, evals
from cone import I, partitions, spectrum, lin, dot
from fractions import Fraction as F
from hashlib import sha256
if not __debug__:raise RuntimeError('Assertions mandatory')
TESTS=[(1,1,1),(2,1,0),(3,2,1),(1,1,0),(3,2,0),(4,3,1),
       (5,3,1),(3,1,1),(4,1,0),(5,1,1),(10,8,1),(11,7,5)]
def diff(x,y):return tuple(a-b for a,b in zip(x,y))
def subdomain(V,P,r):
    D=forms(P)
    c=tuple(sum(j<=k for i,h,j in P) for k in I)
    L=tuple(sum(t)-3*b for t,b in zip(zip(*D),c))
    A=[diff(L,D[r]),diff(D[r-2],D[r]),diff(D[r-1],D[r])]
    for i,a in enumerate(A):V=fastcut(V,a,1<<(40+i))
    return V
def check(p,P,r):
    H,D,T=evals(p,P)
    # D=3*d. Q=6*q. A is the minimum of D, B the lower of the other two.
    Q=[3*(a-c)for a,b,c in H]
    A=D[r]
    B=min(D[r-1],D[r-2])
    assert A>0 and A<=B and max(D)*5<=6*A and sum(p)-3*sum(c for a,b,c in H)>=A
    # All three from one block.
    for i in range(3):
        assert 4*T[i]<3*min(D[i]**2,D[i-1]*D[i-2])
    # Two plus one. Squared comparisons use a strictly positive first factor.
    for i in range(3):
        for j in range(3):
            if i==j:continue
            if i==r:assert Q[i]**2+2*A*Q[j]<4*A*A
            elif j==r:assert Q[i]**2+2*B*Q[j]<4*A*B
            else:
                L=4*A*B-Q[i]**2
                assert L>0 and L*L>4*A*B*Q[j]**2
    # One from each: leading diagonal B, A, A with opposite half-edges Q/2.
    assert Q[r]**2<4*A*A and Q[r-1]**2<4*A*B and Q[r-2]**2<4*A*B
    assert B*Q[r]**2+A*(Q[r-1]**2+Q[r-2]**2)+Q[0]*Q[1]*Q[2]<4*B*A*A
def certify():
    V=init(TESTS)
    n=total=multi=groups=0
    records=sha256()
    for P in partitions():
        W=domclip(V,P,6,5)
        total+=len(W)
        for r in range(3):
            groups+=1
            pts=sorted(spectrum(x)for x,m in subdomain(W,P,r))
            assert len(set(pts))==len(pts)
            multi+=int(bool(pts))
            n+=len(pts)
            records.update((str(P)+' '+str(r)+'\n').encode())
            for p in pts:
                assert p[-1]>=0 and all(a>=b for a,b in zip(p,p[1:]))
                check(p,P,r)
                records.update((','.join(map(str,p))+'\n').encode())
    assert groups==840
    print('Base rays',len(V),'ratio-constrained rays counted by partition',total)
    print('Labelled tests',groups,'nonempty at positive trace',multi,'vertices counted by subdomain',n)
    print('Partitioned list SHA256',records.hexdigest())
    print('Every ownership inequality verified strictly over integer rays.')
if __name__=='__main__':certify()
