"""Extend the area bound to a tradeoff with first-order sensitivity."""
from pathlib import Path
import json
import verify as v
from verify import R
def tolerances(T,tol,D):
 s=T/2
 er=[]
 for j,d in enumerate([D/s,D*R(2).sqrt()/s]):
  er.extend([tol**2/2,tol*d,tol+d**2,tol+3*d,j*tol,d])
 return er
def setup(area,D,eta='1e-5'):
 v.s=R(area)/2
 v.err=tolerances(R(area),R(eta),R(D))
 v.bases=[[v.basis(y,d) for d in range(4)] for y in (v.s,v.s*R(2).sqrt())]
def check(nodes):
 assert nodes[0]['x']==[0,0] and nodes[-1]['x']==[1,0]
 out=[v.evaluate(z) for z in nodes]
 margins=[v.bridge(a,b) for a,b in zip(out,out[1:])]
 return min(t.lower() for t in margins)
if __name__=='__main__':
 cases=json.loads(Path(__file__).with_name('frontier.json').read_text())
 for A,D,eta,nodes in cases:
  setup(A,D,eta)
  q=check(nodes)
  print('area <=',A,'state norm error <=',eta,'forces sensitivity >',D,'intervals',len(nodes)-1,'min margin',q.str(8))
  assert q>0
