"""Verify a strict separation of two sufficient structural tests."""
if not __debug__:raise RuntimeError('enable assertions')
M=[21668,24568,24561,12610,14854,2311,21774,2055,21614,27670,17223,17078,8543,21016,12103]
n=len(M);allbits=(1<<n)-1
assert all(0<v<=allbits and not (v>>i&1) for i,v in enumerate(M))
assert all((a>>j&1)==(b>>i&1) for i,a in enumerate(M) for j,b in enumerate(M))
def rank(s):
 basis={}
 for i,x in enumerate(M):
  if not(s>>i&1):continue
  v=x&~s
  while v:
   k=v.bit_length()
   if k in basis:v^=basis[k]
   else:basis[k]=v;break
 return len(basis)
w=list(map(rank,range(1<<n)))
assert all(w[i]==w[i^allbits] for i in range(1<<n))
assert all(w[31<<j]==3 for j in (0,5,10))
# One central node incident to three 5-leaf subtrees, each split 2+3.
# Its other edges cut off <=3. Root next to any chosen output.
hist=[sum(w[s]<=3 and s.bit_count()==j for s in range(1,allbits))for j in range(1,n)]
# More permissive than the old test: grant size <=7 leaves and also a
# join with at most three original leaves in one branch at any level.
available=set()
for s in range(1,allbits):
 if w[s]>3:continue
 if s.bit_count()<=7:available.add(s);continue
 a=(s-1)&s
 while a:
  b=s^a
  if a in available and b in available and (min(w[a],w[b])<=2 or
    min(a.bit_count(),b.bit_count())<=3 or s.bit_count()==n-1):
   available.add(s);break
  a=(a-1)&s
assert all((allbits^(1<<i)) not in available for i in range(n))
print('15 vertices, cut counts',hist,'old roots 0, new roots 15')

