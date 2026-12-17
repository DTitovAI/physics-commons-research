"""Exact geometry and independent entropy enumeration on small tripartite laws."""
from basis import check_basis,v,r,dots,F,product
from collections import Counter
from math import log2
check_basis()
E={2,3,5,6}
def combine(x,y,s=None):
 if s is None:s=[1]*14
 d=[y/4 if j in E else F(s[j-1]) for j in range(1,15)]
 return [x*a+sum(q*b for q,b in zip(d,row)) for a,*row in zip(v,*r)]
def chart(x,y):
 h=combine(F(x),F(y))
 t=h[-1]
 assert t==14+y+4*x and t>0
 return [a/t for a in h]
def inverse(h):
 x,*d=dots(h)
 return x/d[0],4*d[1]/d[0]
u=[int(bool(i&3)) for i in range(1,16)]
assert dots(u)[0]==-1
for x in range(5):
 for y in range(1,8):
  z=chart(x,y)
  assert inverse(z)==(x,y)
  t=F(2,3)
  x1,y1=inverse([a*t+(1-t)*b for a,b in zip(z,chart(0,0))])
  assert x*y1==y*x1 and 0<y1<y
  assert all(b>0 for b in dots(z)[1:])
  neg=combine(F(-1,32),F(y))
  h=[a-b*F(1,32) for a,b in zip(neg,u)]
  assert dots(h)[0]==0 and min(dots(h)[1:])>0
print('35 projective segments, inverses and negative-X interior witnesses verified')
def H(law):
 c=Counter(law)
 return sum(t*log2(len(law)/t) for t in c.values())/len(law)
def compute(triples,valid=True):
 m=1+max(z for i,j,z in triples)
 assert len(set((i,j) for i,j,z in triples))==len(set(triples))
 I={i:{t for b,j,t in triples if b==i} for i,j,z in triples}
 J={j:{t for i,b,t in triples if b==j} for i,j,z in triples}
 assert all((I[i]&J[j])=={z} for i,j,z in triples)==valid
 laws=[]
 for i,j,z in triples:
  for a in range(2**m):
   c=(i,a&~sum(1<<t for t in I[i]))
   d=(j,a&~sum(1<<t for t in J[j]))
   laws.append((a,a^(1<<z),c,d))
 h=[H([tuple(row[i] for i in range(4) if b&(1<<i)) for row in laws]) for b in range(1,16)]
 x,*ds=dots(h)
 r0=H([q[0] for q in triples])
 assert abs(r0-H([q[1] for q in triples]))<1e-9
 a=H([q[2] for q in triples])
 e=H(triples)
 p=r0+a-e
 assert all(abs(ds[i-1]-p)<1e-9 for i in E)
 assert abs(h[-1]-m-e)<1e-9
 error=abs(x-(2*a-r0-3*p-1))
 if valid:assert error<1e-9
 else:assert error>.1
 return len(laws),error
for m in (5,7,9):
 laws=[((z-s)%m,(z+s)%m,z) for z in range(m) for s in (0,1)]
 n,err=compute(laws)
 print('cyclic lift',m,'colors,',n,'equiprobable samples, identities passed')
# Variable degrees, nonuniform color marginal and endpoint symmetry.
n,err=compute([(0,0,0),(1,1,0),(1,1,0),(2,2,1),(1,2,2),(2,1,3)])
print('variable degree lift,',n,'samples, identities passed')
n,err=compute([(0,0,0),(1,1,0),(0,1,1),(1,0,1)],False)
print('negative control, extra color in intersection changes X by',round(err,6),'bits')
