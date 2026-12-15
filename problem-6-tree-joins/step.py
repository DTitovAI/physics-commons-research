from algebra3 import *
from collections import defaultdict
nodes=[[],[56,1],[56,-1],[56,1,7,1],[56,1,25,1],[56,1,7,1,25,1]]
def planes():
 for p in range(1,64):
  for q in range(p+1,64):
   if q<(p^q) and F[p][q]%2==0:yield p,q
def case(d):
 n,p,q,r,s,t=d;u=state(nodes[n]) if n<6 else extra
 # Right labels in low two bits (Z stride 8). X1 X2; Z1 Z2 or Z1 Y2 or Y1 Y2
 a,b=3,24+[0,2,3][r]
 assert F[a][b]%2==0
 v=[]
 for k in range(64):
  l=(9 if r==2 else 8)*(F[k][p]%2)+2*(F[k][q]%2)
  z=O
  for e,f in product(range(2),repeat=2):
   i,j=(p*e)^(q*f),(a*e)^(b*f)
   h=((F[p][q]+F[a][b])*e*f+F[i][k]+F[j][l])%4
   assert h%2==0
   w=(((j^l)|((j^l)>>3))&3).bit_count()
   z=add(z,scl((1-h)*s**e*t**f,prod(u[i^k],[(7,0),R,E][w])))
  v.append(z)
 assert sign(v[0])>0
 return v

new=case([1,1,48,0,1,1])
extra=[(x//8,y//8) for x,y in new]
assert all(scl(8,z)==v for z,v in zip(extra,new))
states=[state(p) for p in nodes]+[extra]
def trial(d):
 if len(d)==2:return advance(extra,*d)
 return case(d)
def specs(which):
 if which==1:
  for p,s in product(range(1,64),(1,-1)):yield (p,s)
 for n in [range(6),[6],range(7)][which]:
  for p,q in planes():
   for r,s,t in product([2] if which==2 else (0,1),(1,-1),(1,-1)):yield n,p,q,r,s,t
