"""A Choi graph with 14 inputs, outside rank-width 3."""
if not __debug__:raise RuntimeError('enable assertions')
M=[122,11009,11632,20881,22509,85,31413,18008,27166,19922,21140,838,17496,326,6104]
n=len(M);allbits=(1<<n)-1
assert n==15 and all(0<v<=allbits and not (v>>i&1) for i,v in enumerate(M))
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
out=1<<14
A=127;B=127<<7
w=list(map(rank,range(out)))
assert A+B==out-1 and w[A]<=3 and w[B]<=3
def rooted(cap):
 possible=set()
 for s in range(1,out):
  if w[s]>cap:continue
  if s.bit_count()<=cap:possible.add(s);continue
  t=(s-1)&s
  while t:
   if t in possible and s^t in possible:possible.add(s);break
   t=(t-1)&s
 return [sum(s.bit_count()==k for s in possible) for k in range(1,n)]
a=rooted(3);b=rooted(4)
assert not a[-1] and b[-1]
print("seven-site cuts",w[A],w[B],"rank-width 4, rooted width-three counts",a)

