"""Four check generators on seven sites. Enumerate the hard kernel multisets."""
from itertools import combinations,product
from functools import reduce
from operator import xor
from collections import Counter
def span(rows):
 s=[0]
 for h in rows:s += [j^h for j in s]
 return s
def wedge(a,b):
 return sum(((a>>i&b>>j)^(a>>j&b>>i))%2 << l for l,(i,j) in enumerate(combinations(range(4),2)))
P=[(i,j,i^j)for i,j in combinations(range(1,16),2)if j<(i^j)]
dual=[tuple(v for v in range(1,16) if all((v&a).bit_count()%2==0 for a in p)) for p in P]
assert sorted(dual)==P
def remaining():
 w=[wedge(a,b)for a,b,c in dual]
 for idx in combinations(range(35),7):
  a,b,c,d,e,f,g=idx
  if w[a]^w[b]^w[c]^w[d]^w[e]^w[f]^w[g]:continue
  if max(Counter(x for i in idx for x in P[i]).values())<=2:yield idx
def classes():
 todo=set(remaining())
 print("residual",len(todo),flush=True)
 gl=[]
 for u in product(range(1,16),repeat=4):
  M=span(u)
  if len(set(M))<16:continue
  gl.append([P.index(tuple(sorted([M[a],M[b],M[c]])))for a,b,c in P])
 assert len(gl)==20160
 while todo:
  u=min(todo)
  orbit={tuple(sorted(p[i] for i in u))for p in gl}
  assert orbit<=todo
  print("kernel orbit",u,len(orbit),flush=True)
  todo-=orbit;yield u
def make(u,sign):
 xz=[dual[j][:(2)] if not (sign>>i&1) else dual[j][1::-1] for i,j in enumerate(u)]
 return [sum((((a>>k)&1)+128*((b>>k)&1))<<j for j,(a,b) in enumerate(xz))for k in range(4)]
if __name__=='__main__':
 with open("patterns.txt","w") as out:
  for u in classes():
   for i in range(128):print(*make(u,i),file=out)

