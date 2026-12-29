"""Problem 82, an eight-by-eight control on the same axes as the second theorem.
All output assignments, including failures, enter the local optimization.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json,sys
if not __debug__: raise RuntimeError('use assertions')
v=[(0,0,5),(5,0,0),(0,5,0),(3,0,4),(0,3,4),(-3,0,4),(0,-3,4),(4,0,3)]
def settings(sign):
    return [[str(F(h,10)) for h in (5+z,5-z,x,sign*y)] for x,y,z in v]
rho=dict(diagonal=['4/5',0,0,'1/5'],upper=[[0,0],[0,0],['2/5',0],[0,0],[0,0],[0,0]])
# Three CHSH forms and their transposes, failing outcomes mapped to +1.
W=[[0 for _ in v] for _ in v]
for p,q,r,t in [(0,1,3,5),(0,2,4,6),(0,1,7,5)]:
    for x,y,w in [(p,r,1),(p,t,1),(q,r,1),(q,t,-1)]:
        W[x][y]+=w
        W[y][x]+=w
assert all(any(row) for row in W)
labels=[1,-1,1]
C=[[[[s*i*j for j in labels] for i in labels] for s in row] for row in W]
test=dict(rho=rho,alice=settings(-1),bob=settings(1),bell=C)
path=Path(__file__).resolve().parent/'submission'/'witness.json'
if sys.argv[1:]==['--create']:
    with path.open('x') as out:json.dump(test,out,separators=(',',':'))
assert json.loads(path.read_text())==test
assert sum(map(sum,W))==12
bound=max(sum(abs(sum(x*w for x,w in zip(a,row))) for row in W) for a in product([-1,1],repeat=8))
assert bound==12
def value(eta):
    p=F(0)
    for m,a in enumerate(v):
        for n,b in enumerate(v):
            ideal=F(4*a[0]*b[0]+4*a[1]*b[1]+5*a[2]*b[2],125)
            singles=F(3*(a[2]+b[2]),25)
            p+=W[m][n]*(eta**2*ideal+eta*(1-eta)*singles+(1-eta)**2)
    return p
for eta in (F(0),F(33,50),F(2,3),F(1)):
    gap=value(eta)-bound
    assert gap==eta*(370*eta-288)/25
    print('eta',eta,'value',value(eta),'gap',gap)
assert value(F(33,50))<12 and value(1)>12
print('All eight inputs on each side used. Local bound:',bound)
