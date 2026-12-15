"""Six-spin certificate. Run without -O. All decisions use integer arithmetic.
Eigenvectors and Cholesky factors are only proposals for the verifier."""
import numpy as np,itertools
moves=[(1,0),(0,1),(1,1),(-1,0),(0,-1),(-1,-1)]
def children(S):
 for x,y in S:
  for u,v in moves:
   if (x+u,y+v) not in S:
    T=S|{(x+u,y+v)}
    x0,y0=min(T)
    yield frozenset((a-x0,b-y0) for a,b in T)
def edges(S):
 p=sorted(S)
 return tuple((i,j) for j,(x,y) in enumerate(p) for i,(u,v) in enumerate(p[:j]) if (x-u,y-v) in moves)

def cycle(S):
 return any({(a+u,b+v) for u,v in moves}==set(S)
            for x,y in S for i,j in moves for a,b in [(x+i,y+j)])
def shapes(K):
 ss={frozenset({(0,0)})}
 for k in range(1,K+1):
  good={}
  for S in sorted(tuple(sorted(t)) for t in ss):
   E=edges(S)
   # Tables of actual labelled graphs, no isomorphism hash.
   if E not in good:
    j=len(set(good.values()))
    for perm in itertools.permutations(range(k)):
     EP=tuple(sorted((tuple(sorted((perm[a],perm[b]))) for a,b in E),key=lambda x:x[::-1]))
     assert EP not in good or good[EP]==j
     good[EP]=j
   deg=sorted(sum(a in e for e in E) for a in range(k))
   if deg==[2]*6:assert cycle(S)
  reps={}
  for E in good:
   reps.setdefault(good[E],E)
  # Need original labelling of the first shape in each isomorphism class.
  for S in reversed(sorted(tuple(sorted(t)) for t in ss)):
   E=edges(S)
   reps[good[E]]=E
  print('size',k,'translations',len(ss),'graphs',len(reps),flush=True)
  yield list(reps.values())
  if k<K:ss={t for S in ss for t in children(S)}
def vecops(k):
 d=2**k
 bc=np.array([i.bit_count() for i in range(d*d)])
 I=np.concatenate([np.where(bc==a)[0] for a in range(2*k+1)])
 X=[];Y=[];splits=[]
 for i in range(2*k+1):
  a=I[bc[I]==i]
  splits.append((a,len(X)))
  X.extend(np.repeat(a,len(a)));Y.extend(np.tile(a,len(a)))
 X=np.array(X);Y=np.array(Y)
 table=np.empty(d**4,dtype='i')
 table[X*d*d+Y]=np.arange(len(X),dtype='i')
 def flip(w):return (w%d)*d+(w//d)
 ii=table[flip(X)*d*d+Y]
 jj=table[X*d*d+flip(Y)]
 # Partial transpose conjugated by unsigned bit complement X^tensor k.
 gamma=table[((X//d)*d+(d-1-Y%d))*d*d+((Y//d)*d+d-1-X%d)]
 return X,Y,ii,jj,gamma,splits
class System:
 def __init__(self,k):
  self.k=k;self.d=2**k
  self.X,self.Y,self.a,self.b,self.c,self.splits=vecops(k)
 def swap(self,A):
  w=.5*(A+A[self.a])
  return .5*(w+w[self.b])
 def flip(self,A):return A[self.c]
 def lin(self,E,lam,diag):
  d=self.d;k=self.k
  X,Y=self.X,self.Y
  A=(X==Y)*(k*lam*1000)
  def add(i,j,v):
   b=((X>>i)^(X>>j))&1
   A[:]+=v*((1-2*b)*(X==Y)+2*((X^((1<<i)|(1<<j)))==Y)*b)
  for i,j in E:
   add(i,j,500000);add(i+k,j+k,500000)
   add(i,j+k,-500000);add(i+k,j,-500000)
  for i in range(k):add(i,i+k,-50000*diag)
  return A
 def proj(self,A):
  B=np.zeros_like(A);m=0
  for j,(u,start) in enumerate(self.splits[:self.k+1]):
   n=len(u)
   w,U=np.linalg.eigh(A[start:start+n*n].reshape(n,n))
   m=min(m,w[0])
   neg=w<0
   if neg.any():
    v=(U[:,neg]*w[neg])@U[:,neg].T
    B[start:start+n*n]=v.ravel()
    if j<self.k:
     o=self.splits[-1-j][1]
     B[o:o+n*n]=v.ravel()[::-1]
  return B,m
 def solve(self,Q,steps=96):
  Q=self.swap(Q/1e6)
  A=Q.copy();B=0*A
  for i in range(steps):
   p,u=self.proj(A);q,v=self.proj(B)
   # project reflected positive tuple onto affine set
   diff=.5*(self.swap(A-2*p+self.flip(B-2*q))-Q)
   A-=p+diff
   B-=q+self.flip(diff)
   if i in (0,3,7,15,31,63,steps-1):
    bt=B-self.proj(B)[0]
    X=Q-self.swap(self.flip(bt))
    _,m=self.proj(X)
    if m>-.0004:
     bt=.5*(bt+bt[::-1])
     for u,z in self.splits:
      n=len(u)
      t=bt[z:z+n*n].reshape(n,n)
      t[:]=.5*(t+t.T)
     return np.rint(bt*10**6).astype(np.int64),i+1
  raise ArithmeticError("projection did not converge")
def pd(A):
 """A is an integer array in units of 1/4000000."""
 assert A.dtype==np.int64 and np.array_equal(A,A.T)
 n=len(A)
 assert n<=924 and int(np.abs(A).max())<=500000000
 L=np.linalg.cholesky(A/4000000-.001*np.eye(n))
 assert np.isfinite(L).all() and abs(L).max()<12
 R=np.rint(10**7*L).astype(np.int64)
 # Bound the dot products of any two rows, including partial sums.
 rows=np.sum(R**2,axis=1,dtype=np.uint64)
 # Each term is below 120000000**2 and even 924 such terms fit uint64.
 assert int(rows.max())<10**17 and int(abs(R).max())<120000000
 D=25000000*A - R@R.T
 # Diagonal dominance of the exact residual, not of rounded eigenvalues.
 assert abs(D).max()<10**14
 assert np.all(np.diag(D)>0) and np.all(2*np.diag(D)>np.sum(np.abs(D),axis=1))
def verify(system,E,diag,goal,B):
 s=system
 k=s.k
 I=(s.X==s.Y).astype(np.int64)
 assert B.shape==s.X.shape and B.dtype==np.int64 and abs(B).max()<10**8
 B=B+2400*I
 # Check Y and P(Q-Gamma(Y))P+(I-P), always multiplied by 4*10^6
 T=s.lin(E,goal,diag)-s.flip(B)-10**6*I
 T=T+T[s.a]
 V=T+T[s.b]+4000000*I
 for W in (4*B,V):
  assert np.array_equal(W,W[::-1])
  for u,z in s.splits[:k+1]:
   n=len(u)
   pd(W[z:z+n*n].reshape(n,n))
def lattice():
 A=np.eye(144,dtype=np.int64)*11600000
 for i,j in edges([(i//12,i%12) for i in range(144)]):A[i,j]=A[j,i]=4000000
 assert np.sum(A==4000000)==770
 pd(A)
def main():
 assert __debug__
 lattice()
 for k,es in enumerate(shapes(6),1):
  if k==1:continue
  s=System(k)
  for j,E in enumerate(es):
   search=[0,0,1756,1824,1920,1925,1935][k]
   goal=[0,0,1760,1830,1925,1930,1945][k]
   diag=30
   if k==6 and j in (9,17):diag=29;search=1940
   if all(sum(i in e for e in E)==2 for i in range(k)) and k==6:
    search=1996;goal=2000
   B,n=s.solve(s.lin(E,search,diag))
   verify(s,E,diag,goal,B)
   print('OK',k,j,goal,'steps',n,flush=True)
if __name__=='__main__':main()
