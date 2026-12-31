"""Exact subquartic block certificate. Python 3.9 or later. Run with assertions on."""
from itertools import combinations,permutations
from functools import lru_cache
@lru_cache(None)
def maps(k):
 return [tuple(sum(1<<p[i] for i in range(k) if m>>i&1) for m in range(1<<k)) for p in permutations(range(k))]
def pieces(k,d,canon=True):
 pairs=[m for m in range(1<<k) if bin(m).count("1")==2]
 outer=[m for m in range(1<<k) if bin(m).count("1")>=2]
 maps0=maps(k) if canon else ()
 for mask in range(1<<len(pairs)):
  edges=tuple(e for i,e in enumerate(pairs) if mask>>i&1)
  if any(tuple(sorted(p[e] for e in edges))<edges for p in maps0):continue
  subgroup=[p for p in maps0 if tuple(sorted(p[e] for e in edges))==edges]
  deg=[sum(e>>i&1 for e in edges) for i in range(k)]
  if max(deg)>d:continue
  def step(start,cols,deg):
   if any(tuple(sorted(p[e] for e in cols))<cols for p in subgroup):return
   if min(deg)>=2:
    seen=1
    while True:
     before=seen
     for m in edges+cols:
      if m&seen:seen|=m
     if seen==before:break
    if seen==(1<<k)-1:yield (k,edges,cols)
   allowed=sum(1<<i for i in range(k) if deg[i]<d)
   for i in range(start,len(outer)):
    e=outer[i]
    if not (e&~allowed) and bin(e).count("1")<=d:yield from step(i,cols+(e,),[x+((e>>j)&1) for j,x in enumerate(deg)])
  yield from step(0,(),deg)

from math import comb,gcd
from functools import reduce
Q=1<<72
@lru_cache(None)
def parts(k):
 if k==0:return [()]
 a=1<<(k-1)
 return [v+(a,) for v in parts(k-1)]+[v[:i]+(m+a,)+v[i+1:] for v in parts(k-1) for i,m in enumerate(v)]
@lru_cache(None)
def pats(k,e):
 def key(p):
  m=len(p)
  colors=[next(j for j,b in enumerate(p) if b>>i&1) for i in range(k)]
  masks=[sum(1<<j for j,b in enumerate(p) if b&t) for t in range(1<<k)]
  ff=1
  for j in range(1,m):ff*=Q-j
  return m,ff,colors,masks
 return [key(p) for p in parts(k) if all(not any((g&u)==g for u in p) for g in e)]
bit=[bin(m).count("1") for m in range(1<<8)]
def calc(k,e,c,d):
 core=[1<<i for i in range(k) if sum(m>>i&1 for m in e+c)<d]
 aux=sorted(m for m in set(c) if bit[m]<d)
 marked=([(0,i,j) for i,j in combinations(core,2) if i+j not in e]+
         [(1,i,j) for i in core for j in aux if not i&j]+
         [(2,i,j) for i in aux for j in aux if i<j or i==j and c.count(i)>1])
 H=0
 J={a:0 for a in marked}
 for m,ff,colors,M in pats(k,e):
  z=ff
  for g in c:z*=Q-bit[M[g]]
  H+=z
  quot={i:z//(Q-bit[M[i]]) for i in aux}
  for key in marked:
   typ,i,j=key
   if typ==0:
    if M[i]==M[j]:J[key]+=z
   elif typ==1:
    if not M[i]&M[j]:J[key]+=quot[j]
   else:J[key]+=quot[i]//(Q-bit[M[j]])*(Q-bit[M[i]|M[j]])
 return H,set((Q*j-H)//(Q-1) for j in J.values())
def coeff(v):
 x=[]
 while v:
  a=(v+Q//2)%Q-Q//2
  x.append(a);v=(v-a)//Q
 return x or [0]
def ref(d):return calc(d,(),((1<<d)-1,)*d,d)[0]

def add(a,b):return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def mul(a,b):return [sum(a[i]*b[k-i] for i in range(max(0,k+1-len(b)),min(len(a),k+1))) for k in range(len(a)+len(b)-1)]
def power(a,d):
 b=[1]
 for _ in range(d):b=mul(b,a)
 return b
def sc(a,c,p,q):
 n=len(a)-1
 v=[sum(comb(j,i)*a[j]*c**(j-i) for j in range(i,n+1))*p**i*q**(n-i) for i in range(n+1)]
 while len(v)>1:
  if abs(v[-1])<=abs(v[0]):return False
  v=[v[-1]*v[i]-v[0]*v[-1-i] for i in range(1,len(v))]
  div=reduce(gcd,v)
  v=[x//div for x in v]
 return True
H,T=calc(4,(),(7,15,15,15),4)
T=next(iter(T))
def ring(m):return add(mul(power([-1,1],m-1),power(coeff(H),m)),power(coeff(-T),m))

@lru_cache(None)
def basis(n,c,p,q):
 # Clear denominators after z=c+(p/q)(1+x)/(1-x)
 return [mul(power([q*c+p,p-q*c],i),power([q,-q],n-i)) for i in range(n+1)]
def modsq(a,n,c,p,q):
 columns=basis(n,c,p,q)
 v=[0]*(n+1)
 for t,row in zip(a,columns):
  if t:
   for i,j in enumerate(row):v[i]+=j*t
 w=[(-1)**(j//2)*v[j] for j in range(n+1)]
 res=[0]*(n+1)
 for j,u in enumerate(w):
  res[j]+=u*u
  for k in range(j%2,j,2):res[(j+k)//2]+=2*u*w[k]
 return res
def checkpos(v,r=0):
 if v[0]<=0 or v[-1]<=0:return False
 if min(v)>=0:return True
 if r>=18:return False
 # [0,1] and [1,infinity]
 def shift(b):
  x=list(b)
  for i in range(len(b)-1,0,-1):
   for j in range(i-1,len(b)-1):x[j]+=x[j+1]
  return x
 return checkpos(shift(v),r+1) and checkpos(shift(v[::-1]),r+1)


from fractions import Fraction as F
def complete_or_minuse(g):
 k,e,c=g
 N=k+len(c)
 edges=list(e)+[(1<<j)+(1<<i) for j,v in enumerate(c,k) for i in range(k) if v>>i&1]
 return any(bit[a]==4 and all(bit[a&x]==1 for x in edges) for a in range(1<<N))
def collect():
 data={}
 total=0
 A=ref(4);B=calc(4,(3,5,6,9,10,12),(15,),4)[0]
 assert coeff(A)==[-675,1930,-2236,1400,-524,120,-16,1]
 for k in range(2,6):
  for g in pieces(k,4):
   _,e,c=g
   total+=1
   assert k+len(c)<=15 and len(e)+sum(bit[j] for j in c)<=20
   h,ts=calc(*g,4)
   if h==A or h==H:
    assert k+len(c)==8 and complete_or_minuse(g)
    assert len(e)+sum(bit[j] for j in c)==(16 if h==A else 15)
    assert ts==(set() if h==A else {T})
   if h==B:
    assert k+len(c)==5 and len(e)+sum(bit[j] for j in c)==10 and not ts
   data.setdefault(h,set()).update(ts)
  print('cover through',k,'representatives',total,'polynomials',len(data),'responses',sum(map(len,data.values())))
 return data,A,B

def response(a,g,c,p,q,l,r,x=None):
 n=len(a)-1
 assert len(g)<=n+1
 if x is None:x=modsq(a,n,c,p,q)
 y=modsq(g,n,c,p,q)
 return checkpos([l*l*s-r*r*t for s,t in zip(x,y)])

def main():
 assert __debug__
 data,A,B=collect()
 assert (len(data),sum(map(len,data.values())))==(19701,337560)
 assert mul([-1,1],ring(1))==mul([0,1],coeff(A))
 for c,p,q,l,r in [(0,4,1,11,5),(1,27,8,13,5)]:
  for h,ts in data.items():
   if h in (A,B):continue
   a=coeff(h);n=len(a)-1
   assert sc(a,c,p,q)
   x=modsq(a,n,c,p,q)
   for u in ts:
    lim=(l,r) if (h,u)==(H,T) else (6,5)
    assert response(a,coeff(u),c,p,q,*lim,x)
  assert response(coeff(H),coeff(T),c,[417,358][c],100,6,5)
  radius=F(p,q);b=radius-(1-c);L=F(l,r)
  assert L<b and L*F(6,5)<b
  j=4+c
  assert L**j<b**(j-1)
  for m in range(2,j):
   if (c,m)!=(1,4):assert sc(ring(m),c,p,q)
  for cap,links in ((F(6,5),3),(L,10)):
   z=(cap/b)**links/b
   assert z<=F(1,45) and (b+1)*z/(1-z)<=F(1,10)
  print('centre',c,'strict interior and transfer tests passed')
 for m,c,low in [(1,0,41770),(1,1,35837),(4,1,33765)]:
  f=ring(m)
  assert not sc(f,c,low,10000) and sc(f,c,low+1,10000)
  print('ring',m,'centre',c,'radius in [',low,'/10000,',(low+1),'/10000 )')
 assert F(3,2)*F(11,10)**2/44<F(1,20)
 assert (1+F(1,16))**3<F(5,4) and (1+F(1,16))**4<F(4,3)
 print('all exact checks passed')

if __name__=='__main__':main()
