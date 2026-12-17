"""Exact finite summands of (1). Computationally costly. No tail oracle.
Use python3 -B series.py 3 to print the first three rational summands after -X.
"""
from basis import F,M,combinations,product
from collections import Counter
from itertools import islice
def solve(M,rhs):
 m=len(M)
 a=[list(map(F,row))+[F(t)] for row,t in zip(M,rhs)]
 for j in range(m):
  p=next((k for k in range(j,m)if a[k][j]),None)
  if p is None:return None
  a[j],a[p]=a[p],a[j]
  a[j]=[x/a[j][j] for x in a[j]]
  for k in range(m):
   if k!=j:a[k]=[q-a[k][j]*w for q,w in zip(a[k],a[j])]
 return tuple(row[-1] for row in a)

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def norm2(a,b):return sum((x-y)**2 for x,y in zip(a,b))
def radius(lam,j):return lam/2**(3*j+6)
def energy(z,prefix,lam):
 return sum(z)-lam*dot(z,z)+sum(lam*norm2(z,a)/2**(j+1) for j,a in enumerate(prefix,1))
def weights(k):
 assert k>=256
 return [F(1,k)]*2+[F(k)]+[F(2048*k)]*11

def entropy_cut(rows,w):
 N=len(rows)
 def bound(m):
  j=pow(m,N).bit_length()-1
  return F(j,N),F(j+1,N)
 lo,hi=bound(N)
 boxes=[]
 for s in range(1,16):
  hist=Counter(tuple(row[i] for i in range(4) if s>>i&1) for row in rows)
  u,v=lo,hi
  for m in hist.values():
   a,b=bound(m)
   u-=F(m,N)*b
   v-=F(m,N)*a
  boxes.append((u,v))
 def endpoint(i,top):
  return sum(c*pair[top^(c<0)] for c,pair in zip(M[i],boxes))
 return tuple(endpoint(i,True)/q for i,q in enumerate(w,1)),endpoint(0,False)

def cuts(k):
 w=weights(k)
 for p in (F(24,k),F(1,24*k)):
  yield (F(0),p*p/w[1],*(1/q for q in w[2:])),p/3
 n=1
 while True:
  for table in product(range(1,n+1),repeat=4*n):
   yield entropy_cut([table[i:i+4] for i in range(0,4*n,4)],w)
  n+=1

def vertices(rows,lower,upper):
 # Rows mean a.z >= b. At a vertex the free coordinates
 # are determined by an independent subset of active rows.
 m=len(lower)
 for q in range(min(m,len(rows))+1):
  for free in combinations(range(m),q):
   fixed=[j for j in range(m) if j not in free]
   for vals in product(*[([lower[j]] if upper[j] is None else
                           [lower[j],upper[j]]) for j in fixed]):
    if sum(vals)>8:continue
    x=[F(0)]*m
    for j,v in zip(fixed,vals):x[j]=v
    for eqs in combinations(rows,q):
     vals2=solve([[a[j] for j in free] for a,b in eqs],
                 [b-sum(a[j]*x[j] for j in fixed) for a,b in eqs])
     if vals2 is None:continue
     for j,v in zip(free,vals2):x[j]=v
     if any(x[j]<lower[j] or (upper[j] is not None and x[j]>upper[j]) for j in free):continue
     if all(dot(a,x)>=b for a,b in rows):yield tuple(x)

def sequence(rows,m=14,lam=F(1,64)):
 zero=[F(0)]*m
 Q=[((-1,)*m,-8)]
 anchors=[]
 vertices_now=None
 for n,(a,b) in enumerate(rows,1):
  assert len(a)==m and min(a)>=0
  if b>0 and (tuple(a),b) not in Q:
   Q.append((tuple(a),b))
   vertices_now=None
  if vertices_now is None:
   vertices_now=sorted(set(vertices(Q,zero,[None]*m)))
  for j,u in enumerate(anchors,1):
   if all(dot(c,u)>=t for c,t in Q):continue
   r=radius(lam,j)
   lo=[max(F(0),v-r) for v in u]
   hi=[v+r for v in u]
   if (any(dot(c,hi)<t for c,t in Q[1:]) or
       next(vertices(Q,lo,hi),None) is None):
    del anchors[j-1:]
    break
  z=min(vertices_now,key=lambda x:(energy(x,anchors,lam),x))
  anchors.extend([z]*(n-len(anchors)))
  yield z,tuple(anchors)
def terms(k=256):
 prev=(0,)*14
 for z,_ in sequence(cuts(k)):
  a=[(v-u)/w for v,u,w in zip(z,prev,weights(k))]
  yield tuple(dot(a,row[1:]) for row in zip(*M))
  prev=z
if __name__=="__main__":
 import sys
 for j,summand in enumerate(islice(terms(),int(sys.argv[1])),1):
  print(j,*summand)
