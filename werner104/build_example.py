"""Generate one illustrative Bell test inside the theorem. Its L0 verdict
does not verify the theorem. All effect entries are exact in Q(sqrt(3))."""
from fractions import Fraction as F
from itertools import permutations,product
from pathlib import Path
import json
def rat(x):
    q = F(x)
    return q.numerator if q.denominator==1 else str(q)
def pair(x,y): return rat(x) if y==0 else [rat(x),rat(y)]
def eff(w,r,s):
    # w I + (r + sqrt(3) s).sigma
    return [pair(w+r[2],s[2]),pair(w-r[2],-s[2]),pair(r[0],s[0]),pair(-r[1],-s[1])]
def e(axis,weight):
    return [F(weight) if k==axis else F(0) for k in range(3)]
P=list(product((-1,1),repeat=3))
P=[q for q in P if q[0]*q[1]*q[2]==1]
T=[(i,j,d) for i,j in permutations(range(3),2) for d in (-1,1)]
def trine(i,j,d):
    return [eff(F(1,3),e(i,F(-d,3)),e(j,0))]+[eff(F(1,3),e(i,F(d,6)),e(j,F(h,6))) for h in (1,-1)]
def projective(q):
    return [eff(F(1,2),e(0,0),[F(a*b,6) for b in q]) for a in (1,-1)]
def coef(i,j,d,q):
    x,y=d*q[i],q[j]
    return [[a*x,-a*(x+3*y)//2,-a*(x-3*y)//2] for a in (1,-1)]
C=[[coef(*t,q) for t in T] for q in P]
L=max(sum(max(sum(C[x][y][choice[x]][b] for x in range(4)) for b in range(3))
          for y in range(12)) for choice in product(range(2),repeat=4))
assert L==36
data=dict(radicand=3,alice=list(map(projective,P)),bob=[trine(*t) for t in T],bell=C)
out=Path(__file__).resolve().parent/'submission'
out.mkdir(exist_ok=True)
(out/'bell.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
print('4 binary x 12 trine settings, L =',L,'Q(v) = (24+8 sqrt(3)) v')
