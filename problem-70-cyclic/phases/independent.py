"""Independent check. Double description for all 1680 interleavings.
Reconstruct physical coordinates and find positive integer vectors for all 12^3 angular choices.
Requires NumPy for trial vectors. Every accepted verification is integer-only.
"""
import hashlib
import numpy as np
if not __debug__: raise RuntimeError("Assertions required")
from itertools import combinations,permutations,product
from math import gcd
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,m):return tuple(x*m for x in a)
def norm(a):
 m=gcd(*a)
 return tuple(x//m for x in a) if m else a
def primitive(a,b,s,t):return norm(add(scale(a,-t),scale(b,s)))
def canonical(x):return tuple(i for d,r in sorted(zip(x[::2],x[1::2])) for i in (d,r))
e=[tuple(int(j==i) for j in range(6)) for i in range(6)]
P=[(add(d,r),d,sub(d,r))for d,r in zip(e[::2],e[1::2])]

def orderings(order=(),used=(0,0,0)):
 if len(order)==9:yield order
 else:
  for i,k in enumerate(used):
   if k<3:
    yield from orderings(order+(P[i][k],),used[:i]+(k+1,)+used[i+1:])
def w(t):
 a,b,c=t
 return tuple(sorted([-a*b,-a*c,-b*c,c*c,a*b,a*c,b*c,a*a,b*b]))
def compute(tests):
 done={}
 # improved double description by face containment
 for order in orderings():
  data=[(u,((1<<6)-1)^(1<<i)) for i,u in enumerate([v for r in P for v in (r[1],r[0])])]
  more=[sub(x,y)for x,y in zip(order,order[1:])]
  more+=[tuple(dot(w(t),j)for j in zip(*order)) for t in tests]
  for k,a in enumerate(more,6):
   vv=[(x,act,dot(x,a))for x,act in data]
   new=[(x,act if s else (act|(1<<k)))for x,act,s in vv if s>=0]
   for x,I,s in vv:
    if s<=0:continue
    for y,J,t in vv:
     if t>=0:continue
     K=I&J
     if any(K&act==K for z,act in data if z!=x and z!=y):continue
     new.append((primitive(x,y,s,t),K|(1<<k)))
   data=new
  for x,act in data:
   z=canonical(x)
   done[z]=1
 return sorted(done)
def grid():
    # Coordinates indexed by the two original tensor factors.
    F=np.zeros((3,3,9,9),dtype=np.int64)
    for r in range(3):
        for i,j in combinations(range(3),2):
            k,l=(i+r)%3,(j+r)%3
            s=(i+l)%3
            assert s==(j+k)%3
            for a,b in [(3*i+k,3*j+l),(3*i+l,3*j+k)]:
                F[r,s,a,b]+=1
                F[r,s,b,a]+=1
    return F

def verify():
    assert sum(1 for _ in orderings())==1680
    X=compute([(3,1,0),(3,2,1)])
    digest=hashlib.sha256(repr(X).encode()).hexdigest()
    assert digest=="8292372f91d00188c9b91524e6662e9f576645a31e07a19a13b05c5cd8d3d3db"
    print("Independent spectrum enumeration",len(X),digest)
    S=sorted(set(permutations((420,84,0)))|set(permutations((355,240,0))))
    K=np.array(list(product(S,repeat=3)),dtype=np.int64)
    F=grid()
    edges=np.einsum('qrs,rsij->qrij',K,F)
    assert int(abs(edges).max())<=420
    row=np.array([(j-i)%3 for i in range(3) for j in range(3)])
    total=0
    for ray in X:
        assert 0<max(ray)<=437
        d=np.array(ray[::2],dtype=np.int64)
        L=np.diag(420*(100*d[row]-d.sum()))
        B=100*np.einsum('r,qrij->qij',np.array(ray[1::2],dtype=np.int64),edges)
        A=L-B
        # The outer products below cannot overflow signed 64-bit integers.
        assert abs(A).max()<=80000000
        q=np.linalg.solve(A.astype(float),np.ones((len(K),9,1)))[:,:,0]
        assert np.isfinite(q).all() and np.min(q)>0
        Y=np.rint(q*1000000000/np.max(q,axis=1,keepdims=True)).astype(np.int64)
        assert Y.min()>0 and Y.max()<=1000000000
        assert 9*80000000*1000000000 < 2**63
        R=np.einsum('qij,qj->qi',A,Y)
        assert R.dtype==np.int64 and R.min()>0
        total+=len(K)
    assert total==231552
    print("Positive integer scaling vectors verified, full angular count",total)
if __name__=='__main__':verify()
