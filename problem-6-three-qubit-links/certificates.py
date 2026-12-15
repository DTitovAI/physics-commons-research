"""Verify pending cases in the quadratic integer ring."""
from step import *
from proofcheck3 import Matrix
import sys
def certs():
 B=Matrix();db=json.loads(Path('fixes.json').read_text())
 U=iter(Path('pending.txt').read_text().splitlines())
 n=0;tight=0;labels=[]
 for label in U:
  labels.append(label);x=list(map(int,next(U).split()))
  assert len(x)==128
  u=list(zip(x[::2],x[1::2]))
  assert sign(u[0])==1
  if label not in db:
   print("additional exact cover needed, trying SciPy",label,flush=True)
   from recover import recover
   db[label]=recover(u,B)
  tight+=int(check(u,B,db[label]))
  n+=1
 assert labels==Path('unresolved.txt').read_text().splitlines() and len(set(labels))==n
 print('exact pending vectors',n,'saturated covers',tight)
 return n
def reconcile(n):
 A=Path('orbits.txt').read_text().splitlines()
 B=Path('run.log').read_text().splitlines()
 assert len(A)==43 and len(B)==44
 total=left=0
 for a,b in zip(A[:-1],B[1:-1],strict=True):
  r=list(map(int,b.split()[:9]))
  assert len(r)==9 and min(r)>=0 and r[:4]==list(map(int,a.split()))
  assert sum(r[4:])==r[3]
  total+=r[3];left+=r[8]
 assert total==55531528 and A[-1]==f'total {total}'
 assert n==left and B[-1]==f'TOTAL {total} PENDING {left}'
 print('fixed-point counts match all 42 groups;',total,'signed cases certified')
if __name__=='__main__':reconcile(certs())

