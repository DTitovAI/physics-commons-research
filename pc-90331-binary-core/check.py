"""Small, direct binary checks for PC-90331. Use Python 3.9+ with assertions on."""
from itertools import combinations
def rk(A):
 D={}
 for r in A:
  while r:
   t=r.bit_length()
   if t not in D:D[t]=r;break
   r^=D[t]
 return len(D)
def proj(G,k):
 return [[1<<j for j in range(i*k,i*k+k)]+G[i*k:i*k+k]for i in range(5)]
def ker(R,m):
 D={}
 for r in R:
  while r:
   t=r.bit_length()-1
   if t not in D:D[t]=r;break
   r^=D[t]
 q=[]
 for a in range(m):
  if a in D:continue
  x=1<<a
  for t in sorted(D):
   x|=(bin(x&D[t]).count('1')%2)<<t
  q.append(x)
 return q
def defect(P,k):
 X={(i,j):ker(P[i]+P[j],5*k)for i in range(5)for j in range(5)if i!=j}
 r=min(3*k-rk(X[i,a]+X[i,b]+X[i,c])for i in range(5)for a,b,c in combinations(set(range(5))-{i},3))
 def form(v,w,R):
  return sum(bin(R[h]&v).count('1')*bin(R[(h+k)%(2*k)]&w).count('1')for h in range(2*k))%2
 s=max(rk([sum(form(x,y,Q)<<i for i,y in enumerate(B))for x in B])for Q in P for B in X.values())
 return r,s
def cycle():
 return proj([(1<<((i-1)%5))^(1<<((i+1)%5))for i in range(5)],1)
def block():
 # binary version of the length-five quaternary array C and its dual
 def gm(a,b):
  s=(a&1)*b
  if a&2:s^=(b<<1)^(7 if b&2 else 0)
  return s
 w=[]
 for j in range(4):
  a,b=(1<<j)%4,(1<<j)//4
  w.append(sum(t<<(2*i) for i,t in enumerate([a,b,a^b,a^gm(2,b),a^gm(3,b)])))
 D=ker(w,10)
 assert len(D)==6
 def col(i,V,h):return sum(((r>>i)&1)<<(j+h)for j,r in enumerate(V))
 return [[col(2*i+t,w,0)for t in range(2)]+[col(2*i+t,D,4)for t in range(2)]for i in range(5)]
def product_code(P,Q):
 k=len(P[0])//2;l=len(Q[0])//2
 return [p[:k]+[t<<(5*k)for t in q[:l]]+p[k:]+[t<<(5*k)for t in q[l:]]for p,q in zip(P,Q)]
def als(P,k):
 def xor(seq):
  s=0
  for a in seq:s^=a
  return s
 A=[[xor(R[(j+k)%(2*k)]for j,r in enumerate(R)if (r>>i)&1)for i in range(5*k)]for R in P]
 assert all(not xor(v)for v in zip(*A))
 assert all(rk(P[i]+P[j])==4*k for i,j in combinations(range(5),2))
 return A
def power(A,k,n):
 def rows():
  m=5*k
  for t in range(n**4):
   for i in range(m):
    r=0
    for j in range(4):
     if (t//n**j)%n!=n-1:r^=A[j+1][i]<<((t+n**j)*m)
    yield r
 return 5*k*n**4-rk(rows())-k*n**4
def MDS(n):
 # w=v p=u(p+q)=z(p+Tq) on the truncated three-variable algebra.
 # T is multiplication by t in F4 with t^2=t+1.
 def eqs():
  for a in range(n**3):
   for t in (0,1):
    for i in (1,2):
     r=0
     if a%n!=n-1:r^=1<<(4*(a+1)+t)
     if (a//n**i)%n!=n-1:
      j=4*(a+n**i);r^=1<<(j+t)
      r^=(1<<(j+t+2)) if i==1 else ((1<<(j+3))if t==0 else (3<<(j+2)))
     yield r
 return 4*n**3-rk(eqs())
if __name__=='__main__':
 for n in (2,4,8,16):
  c=MDS(n);assert c==3*n*n
  print('four-letter example, n, projected nullity',n,c)
 for h in range(3,16):
  n=1<<h
  assert n*(n+1)+2*sum(range(n-2,0,-2))==3*n*n//2
  assert 56*(n*n-4*n+2+2*int(n%3==2))<=n*(n-1)*(n-2)**2
 P=block()
 Q=proj([338,993,616,308,457,78,695,594,539,454],2)
 for name,T,k,r,s in [('cycle',cycle(),1,0,0),('field',P,2,2,0),('middle',product_code(P,cycle()),3,2,0),('nonzero',Q,2,0,2),('mixed',product_code(product_code(P,P),product_code(P,Q)),8,6,2)]:
  assert defect(T,k)==(r,s)
  A=als(T,k)
  for n in (2,4,8):
   if n==8 and k>=3:continue
   a=power(A,k,n)
   assert a<=(4*n*n-2*int(n%3==2))*k
   if n>=8 and s:assert a<=(5*n*n-4*n+2)*k-s*n*(n-1)*(n-2)**2
   print(name,'k r s',k,r,s,'n',n,'excess',a)
