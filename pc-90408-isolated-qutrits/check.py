"""Exact checks for the Pauli-symmetric sectors and the new AME(7,3) states.
Run with Python 3.9+ and assertions on. No packages required.
"""
from itertools import product, combinations, permutations
from collections import Counter
from functools import lru_cache
from math import gcd

def add(a,b,t=1): return tuple((x+t*y)%3 for x,y in zip(a,b))
def dot(a,b): return sum(x*y for x,y in zip(a,b))%3
def neg(a): return tuple(-x%3 for x in a)
def norm(a): return min(a,neg(a))
def Q(x,y): return (dot(x[:2],y[2:])-dot(y[:2],x[2:]))%3
pts=[c for c in product(range(3),repeat=4) if c<neg(c)]
ids={p:i for i,p in enumerate(pts)}
def idx(a):return ids[norm(a)]
lines=sorted({tuple(sorted((i,j,idx(add(x,y)),idx(add(x,y,-1)))))
    for (i,x),(j,y) in combinations(enumerate(pts),2) if not Q(x,y)})
assert len(lines)==40
P=[(0,)*4]+pts
def get(x):return 0 if x==P[0] else idx(x)+1
edges=[[(get(add(x,y)),get(add(x,y,-1))) for y in P]for x in P]
EI=[[int(i==j)*9-((1 if j==0 else 2) if Q(x,y)==0 else -1)
  for j,y in enumerate(P)]for i,x in enumerate(P)]

def bits(s):return sum(1<<i for i in s)
def ones(s):
 while s:
  x=s&-s
  yield x.bit_length()-1
  s-=x
def blocked():
 ll=[bits(L)for L in lines]
 inc=[bits(j for j,L in enumerate(lines) if i in L)for i in range(40)]
 full=(1<<40)-1
 def go(F,one,more,avail):
  miss=full^(one|more)
  if not miss:
   yield F
   return
  size=5
  for a in ones(miss):
   v=avail&ll[a]
   if not v:return
   d=bin(v).count('1')
   if d<size:opt,size=v,d
   if d==1:break
  for j in ones(opt):
   avail^=1<<j
   t=inc[j];u=(one^t)&~more
   if all(inc[i]&u for i in ones(F)):
    yield from go(F|(1<<j),u,more|(one&t),avail)
 b=lines[0][0]
 return set(go(1<<b,inc[b],0,full^ll[0]))

def orbits():
 # Symplectic transvections. Incomplete orbits would only mean more checks.
 cams=[]
 for v in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(1,1,0,0)]:
  h=[idx(add(a,v,Q(a,v)))for a in pts]
  assert sorted(h)==list(range(40))
  cams.append([[bits(h[j+i]for i in ones(b))for b in range(1024)]for j in range(0,40,10)])
 masks=blocked()
 print('minimal sets at fixed flag',len(masks),flush=True)
 assert len(masks)==220833
 while masks:
  f=masks.pop()
  yield tuple(i for i in range(40)if not(f>>i&1))
  q=[f];seen={f}
  for g in q:
   u,v,w,z=g&1023,(g>>10)&1023,(g>>20)&1023,g>>30
   for a,b,c,d in cams:
    h=a[u]|b[v]|c[w]|d[z]
    if h not in seen:q.append(h);seen.add(h)
  masks.difference_update(seen)

@lru_cache(None)
def keep(M):
 # Basis for the restricted row span, with unit-coordinate tests.
 if not M:return ()
 rows=[[r[i]for i in M] for r in EI]
 a=0;pivots=[]
 for j in range(len(M)):
  i=next((h for h in range(a,len(rows)) if rows[h][j]),None)
  if i is None:continue
  rows[i],rows[a]=rows[a],rows[i];u=rows[a]
  for h,v in enumerate(rows):
   if h!=a and v[j]:
    w=[u[j]*x-v[j]*y for x,y in zip(v,u)]
    g=gcd(*w)
    rows[h]=[t//g for t in w] if g>1 else w
  pivots.append(j);a+=1
  if a==len(M):break
 drop={M[j]for i,j in enumerate(pivots) if sum(map(bool,rows[i]))==1}
 return tuple(i for i in M if i not in drop)

def prune(M):
 S=set([0]+[i+1 for i in M])
 pair={(i,j)for i in S for j in S}
 while True:
  old=len(pair)
  for row in edges:
   r=tuple(i for i,(x,y)in enumerate(row) if (x,y)in pair and x in S and y in S)
   for i in set(r)-set(keep(r)):
    x,y=row[i]
    pair.discard((x,y));pair.discard((y,x))
  S={i for i in S if (i,i)in pair and (0,i)in pair}
  if len(pair)==old:break
 return S,pair
def cliques(S,pair):
 def go(R,P,X):
  if not P:
   if not X:yield R
   return
  u=max(P|X,key=lambda i:len(P&adj[i]))
  for v in list(P-adj[u]):
   yield from go(R|{v},P&adj[v],X&adj[v])
   P.remove(v);X.add(v)
 adj={i:{j for j in S if j!=i and (i,j)in pair} for i in S}
 yield from go(set(),set(S),set())
@lru_cache(None)
def restrict(M):
 S,pair=prune(M);out=set()
 if 0 in S:
  for T in cliques(S,pair):
   m=tuple(sorted(i-1 for i in T if i))
   if len(m)<4:continue
   if len(m)==len(M):out.add(m)
   else:out.update(restrict(m))
 return out
def completion():
 stats=Counter()
 for M in orbits():
  if any(all(j not in M for j,y in enumerate(pts) if j!=i and not Q(x,y))
        for i,x in enumerate(pts)):
   stats['perp']+=1
  else:
   assert not restrict(M),M
   stats['pruned']+=1
 print('completion',sorted(stats.items()),flush=True)
 assert stats==dict(perp=1,pruned=86)

def row(s):return [[int(s[j-i])for j in range(len(s))]for i in range(len(s))]
def small(G):
 n=len(G);D={};local={}
 for S in combinations(range(n),3):
  for t in product(range(9),repeat=3):
   a=[0]*n;b=[0]*n
   for j,i in enumerate(S):a[i]=t[j]//3;b[i]=t[j]%3
   c=tuple((x-dot(g,a))%3 for x,g in zip(b,G))
   assert any(c)==any(t)
   D.setdefault(c,set()).add(tuple(a))
   if sum(bool(i)for i in t)==1:local[c]=tuple(a)
 assert len(local)==8*n
 return D,local
def sectors(s):
 G=row(s);n=len(G)
 D,L=small(G)
 # Permutations on syndromes induced by local Clifford graph symmetries
 perms=[{t:t[-1:]+t[:-1]for t in D}]
 assert len(D)==3**n
 if n==7:
  m=2 if s=='0110011' else 1
  def p(t):return tuple(t[(5*i)%7]for i in range(7))
  def g(t):return tuple(dot(r,t)for r in G)
  for j in range(n):
   t=tuple(int(k==j)for k in range(n))
   assert g(p(g(t)))==p(add(neg(t),g(t),m))
  perms.append({t:add(tuple(m*a%3 for a in p(t)),g(p(t)),-1)for t in D})
 def plane(x,y):return tuple(sorted((norm(x),norm(y),norm(add(x,y)),norm(add(x,y,-1)))))
 seen=set()
 for x,y in combinations(sorted(c for c in D if c<neg(c)),2):
  if (x,y) in seen:continue
  T=plane(x,y)
  if T[:2]!=(x,y):continue
  orb=[T];seen.add((x,y))
  for r,t,_,_ in orb:
   for perm in perms:
    V=plane(perm[r],perm[t])
    if V[:2] not in seen:
     seen.add(V[:2]);orb.append(V)
  F=set();sing=set()
  for i,j in ((1,0),(0,1),(1,1),(1,2)):
   c=add(tuple(i*a for a in x),y,j)
   for a in D[c]:
    k=idx((i,j,dot(a,x),dot(a,y)))
    F.add(k)
    if c in L and a==L[c]:sing.add(k)
  yield len(orb),sing,tuple(i for i in range(40) if i not in F)
 assert len(seen)==(3**n-1)*(3**n-3)//48

def kind(m,loc,n):
 S=set(m)
 if len(m)==4:
  assert m in lines
  return 'line'
 if len(m)==10:
  assert any(i in S and all(not Q(pts[i],pts[j])for j in m)for i in m)
  return 'central'
 F=set(range(40))-S
 W=[set(l)for l in lines if set(l)<=F]
 if n==6:
  assert len(m)==24 and len(W)==4
  assert len(set.union(*W))==16
  # Take one plane as vertical and a transverse one as horizontal.
  U,V,A,B=W
  def partner(u,L):
   v=[pts[i]for i in V if idx(add(u,pts[i]))in L]
   v+=[neg(pts[i])for i in V if idx(add(u,pts[i],-1))in L]
   assert len(v)==1
   return v[0]
  for i in U:
   w=partner(pts[i],A)
   assert neg(w)==partner(pts[i],B) and Q(pts[i],w)
  return 'four parallel charts'
 for u,v in combinations(W,2):
  if not u&v:continue
  i=next(iter(u&v))
  if i in loc:return 'local rows'
  a,b=pts[min(u-v)],pts[min(v-u)]
  if all(len({Q(pts[j],pts[i])*Q(pts[j],add(a,b,e))%3
          for j in F if Q(pts[j],pts[i])})==3 for e in [1,2]):
   return 'covered rows'
 raise ValueError((m,loc))
def audit(s):
 C=Counter()
 for k,loc,M in sectors(s):
  if len(loc)>=2:
   assert len(loc) in (2,4)
   if len(loc)==2:
    i,j=sorted(loc)
    assert not Q(pts[i],pts[j])
    assert any(Q(pts[v],pts[i]) or Q(pts[v],pts[j]) for v in range(40)if v not in M)
   tag='local '+str(len(loc))
  else:
   tags={kind(m,loc,len(s)) for m in restrict(M)}
   assert len(tags)==1
   tag=tags.pop()
  C[tag]+=k
 print(s,sorted(C.items()),flush=True)

completion()
for s in ("001110","0110011","0022220"):audit(s)

def phases():
 pairs=list(product(range(3),repeat=2))
 tests=[]
 for a,b in ((1,0),(0,1),(1,1),(1,2)):
  for c in range(3):
   tests.append(tuple((3*i+j,3*((i+a)%3)+(j+b)%3)for i,j in pairs if (a*i+b*j)%3==c))
 count=0;types=Counter()
 for u,v,w in product(range(3),repeat=3):
  beta=tuple((u*i+v*j+w*(i*i+j*j))%3 for i,j in pairs)
  for e in product(range(3),repeat=8):
   z=[a+3*b for a,b in zip(beta,(0,)+e)]
   for line in tests:
    if len({(z[i]-z[j])%9 for i,j in line})!=3:break
   else:
    assert not (u or v or w)
    assert tuple(a//3 for a in z) in quads
    types[(u,v,w)]+=1
    count+=1
 assert count==108
 print('quadratic logical phases',count)
quads={tuple((a*i+b*j+c*i*j+d*i*i+e*j*j)%3 for i,j in product(range(3),repeat=2)) for a,b,c,d,e in product(range(3),repeat=5)}
phases()

# The two explicit seven-qutrit witnesses. Pair arithmetic a+b*omega.
n=7
G='0110011'
x=(0,0,0,0,1,0,2)
y=(1,0,0,1,0,2,2)
zero=(0,0)
roots=[(1,0),(0,1),(-1,-1)]
def mul(A,B):
 a,b=A;c,d=B
 return a*c-b*d,a*d+b*c-b*d
def plus(A,B):return A[0]+B[0],A[1]+B[1]
def conj(A):return A[0]-A[1],-A[1]
def reduce_mod(A,w):return (A[0]+w*A[1])%1009
def witness(mixed):
 z={add(tuple(i*a for a in x),y,j):zero for i,j in product(range(3),repeat=2)}
 assert len(z)==9
 for i,j,t in product(range(3),repeat=3):
  if i<2 and j:continue
  if i==2 and not mixed and j!=1:continue
  k=(-1,-2) if mixed and i==2 else (3,0)
  r=add(tuple(t*b for b in x),y,t+2*j)
  z[r]=plus(z[r],mul(k,roots[(2*int(t==2)+j*t+i*t)%3]))
 assert sum(mul(v,conj(v))[0]for v in z.values())==81
 return z

def words(A,m):
 for S in combinations(range(n),m):
  for u in product(range(1,9),repeat=m):
   a=[0]*n;b=[0]*n
   for i,k in zip(S,u):a[i]=k//3;b[i]=k%3
   c=add(b,tuple(dot(r,a) for r in A),-1)
   yield S,a,b,c

def exactrank_rows(M):
 piv={}
 for v in M:
  for j in range(len(v)):
   d=v[j]
   if d==zero:continue
   if j not in piv:
    piv[j]=v
    break
   r=piv[j]
   v=[plus(mul(a,r[j]),mul(b,(-d[0],-d[1])))for a,b in zip(v,r)]
 return len(piv)
def modrank(M):
 piv={}
 for v in M:
  for j in range(len(v)):
   d=v[j]
   if not d:continue
   if j not in piv:
    piv[j]=v
    break
   r=piv[j]
   v=[(a*r[j]-b*d)%1009 for a,b in zip(v,r)]
 return len(piv)
def example(mixed):
 A=row(G);D=witness(mixed)
 w=next(i for i in range(2,1009) if pow(i,3,1009)==1)
 B=list(D)
 rep={};ix={};columns={}
 for a in product(range(3),repeat=n):
  if a in rep:continue
  for i,t in enumerate(B):
   r=add(a,t);rep[r]=a;ix[r]=i
  columns[a]=[]
 assert len(columns)==243
 results={}
 for m in range(5):
  for S,a,b,c in words(A,m):
   if c in D:
    val=zero
    for t in B:
     val=plus(val,mul(mul(conj(D[add(t,c)]),D[t]),roots[-dot(a,t)]))
    if m<4:assert val==((81,0) if not m else zero)
    elif val!=zero:
     phase=(2*dot(a,tuple(dot(r,a)for r in A))-dot(a,b))%3
     results.setdefault(S,[]).append((tuple(zip(a,b)),mul(val,roots[phase])))
   if m>=4:continue
   # complexified derivative: ket on -c+B, bra on c+B
   r=[0]*18
   for t in B:
    s=add(t,c,-1)
    r[ix[s]]=reduce_mod(mul(conj(D[t]),roots[-dot(a,s)]),w)
    r[9+ix[add(t,c)]]=reduce_mod(mul(D[t],roots[-dot(a,t)]),w)
   columns[rep[c]].append(r)
 rr=Counter(18-modrank(L)for L in columns.values())
 assert rr=={0:198,1:36,2:6,3:3}
 sig={}
 assert len(results)==35
 for S,arr in results.items():
  L=[]
  for j in S:
   d={}
   for v,t in arr:
    u=v[:j]+v[j+1:]
    d.setdefault(u,[zero]*9)[3*v[j][0]+v[j][1]]=t
   L.append(exactrank_rows(list(d.values())))
  sig[S]=tuple(L)
 hist=sorted(Counter(tuple(sorted(v))for v in sig.values()).items())
 fin=set()
 for perm in permutations(range(7)):
  e=tuple(sorted(tuple(sorted((perm[j],v)for j,v in zip(S,T)))for S,T in sig.items()))
  fin.add(e)
 assert len(fin)==420 and any(max(h)>2 for h in sig.values())
 print('mixed',mixed,'kernel',sum(k*v for k,v in rr.items()),'signatures',len(fin),'rank profiles',hist,flush=True)
 return fin
assert len(example(True)|example(False))==840
