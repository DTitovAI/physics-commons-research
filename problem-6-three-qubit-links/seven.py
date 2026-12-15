"""Compute exact logical vectors for all remaining 7 -> 3 checks from seven corners."""
from patterns import *
from step import *
def sym(a,b):
 return (((a>>7)&b).bit_count() ^ ((b>>7)&a).bit_count())&1
def ny(a):return ((a>>7)&a).bit_count()
def phase(a,b):return (ny(a)+ny(b)-ny(a^b)+2*((a>>7)&b).bit_count())%4
def group(h):
 t=[0];s=[0]
 for b in h:
  s+=[(v+phase(i,b))%4 for i,v in zip(t,s)]
  t+=[i^b for i in t]
 return t,s
def project(h):
 G,U=group(h)
 assert len(h)==4 and len(set(G))==16 and not any(i%2 for i in U)
 X=[];Z=[]
 central=[i for i in range(1,16384) if all(not sym(i,b)for b in h)]
 for j in range(3):
  a=next(i for i in central if i not in G)
  b=next(i for i in central if sym(i,a))
  X.append(a);Z.append(b)
  central=[i for i in central if not(sym(i,a) or sym(i,b))]
 H,V=group(X+Z)
 assert len({a^b for a in G for b in H})==1024
 V=[(v+ys(i))%4 for i,v in enumerate(V)]
 for i,j in product(range(64),(1,2,4,8,16,32)):
  assert (V[i]+V[j]+phase(H[i],H[j])-V[i^j]-ph(i,j))%4==0
 q=[]
 for i,g in enumerate(G):
  row=[]
  for j,x in enumerate(H):
   a=g^x;e=(U[i]+V[j]+phase(g,x))%4
   assert e%2==0
   d=7-((a|(a>>7))&127).bit_count()
   b=(1-e)*7**(d//2)
   row.append((0,b) if d%2 else (b,0))
  q.append(row)
 for s in range(16):
  a=[O]*64
  for i,row in enumerate(q):
   op=sub if (i&s).bit_count()%2 else add
   a=[op(x,y)for x,y in zip(a,row)]
  assert sign(a[0])>0
  yield a
if __name__=='__main__':
 cases=[]
 for u in classes():
  for i in range(128): cases.extend(project(make(u,i)))
 assert len(cases)==2048
 with open('seven.dat','w')as out:
  for row in cases:print(*(i for q in row for i in q),file=out)
 print('seven-input branches',len(cases))

