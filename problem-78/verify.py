"""Integer and rational checks of the support obstruction. No floating point LP."""
import itertools as it
import json
from fractions import Fraction as F
from math import comb, prod
from pathlib import Path

def g(k):return k*(k-1)*(k-3)*(k-4)
assert g(8)==1120 and min(map(g,range(9)))==0
cap=sum(F(comb(8,k)*3**(8-k)*g(k),4**8*g(8)) for k in range(9))
assert cap==F(7,2560)
print('Maximum cell probability at most',cap)
# The extremal single-cell distribution for the classical relaxation.
from_center={8:cap}
for t in [4,3,1,0]:
    from_center[t]=F(comb(8,t),4**t)-sum(comb(j,t)*v for j,v in from_center.items())
assert min(from_center.values())>=0
assert all(sum(v*comb(j,t) for j,v in from_center.items())==F(comb(8,t),4**t) for t in range(5))
print('Matching-count probabilities attaining the classical cap',[(j,str(v)) for j,v in sorted(from_center.items())])
duals=json.loads(Path(__file__).with_name('dual.json').read_text())
def basis(point,e):return prod(comb(x,t) for x,t in zip(point,e))
def whole(e,blocks):
    assert len(e)==len(blocks)*2-1 and sum(e)<=4
    factor=comb(blocks[0],e[0])
    for k,m in enumerate(blocks[1:]):
        a,b=e[1+2*k:3+2*k]
        assert a+b<=m
        factor*=comb(m,a)*comb(m-a,b)
    return factor*F(512,4**sum(e))
def certify(name,sizes,exception,domain,target,relation,goal):
    data=duals[name]
    coefs={tuple(map(int,k)):v for k,v in data['terms'].items()}
    assert all(type(v)==int for v in coefs.values())
    val=lambda x:sum(c*basis(x,e) for e,c in coefs.items())
    factor=data['scale']
    assert factor*relation>0
    total=sum(c*whole(e,sizes) for e,c in coefs.items())-sum(map(val,exception))
    assert total==goal*factor
    for row in domain:
        assert val(row)>=factor*int(target(row)), (name,row)
    print(name,'cases',len(domain),'multiplier',factor,'moment sum',total,'bound',goal)
def two(n):return [(u,v) for u in range(n+1) for v in range(n+1-u)]
for t,b in [(1,F(8,5)),(2,F(46,25))]:
    n=8-t
    rows=[(i,j,k) for i in range(n+1) for j,k in two(t)]
    certify('pair'+str(t),[n,t],[],rows,lambda w:w[0]==n and max(w[1:])==t,1,b)
    assert b<2
corners=[(2,)+u+v for u,v in it.product([(0,3),(3,0)],repeat=2)]
rows=[(i,j,k,l,m) for i in range(3) for j,k in two(3) for l,m in two(3)
      if i+max(j,k)<4 and i+max(l,m)<4]
for rel,tag in [(1,'upper'),(-1,'lower')]:
    certify('rectangle_'+tag,[2,3,3],corners,rows,lambda w:w[:4]==(1,1,1,2),rel,F(16,3))
assert F(16,3).denominator>1
# Every word, then a fixed distinct symbol on one fixed site.
b={0:1}
for t in [4,3,2,1,0]:
    b[8-t]=512*comb(8,t)//4**t-sum(comb(8-j,t)*v for j,v in b.items())
assert list(b.values())==[1,70,112,112,176,41]
for m in range(36):
    u={4:m}
    for t in [3,2,1,0]:
        u[8-t]=128*comb(7,t)//4**t-sum(comb(8-j,t)*v for j,v in u.items())
    assert u[8]==m+2
print('Equality case shell counts',b)
# Distinct complementary splits that can both use the same opposite word.
# A shared antipode gives a binary subcube. Distances among the four
# intermediate vertices force intersection 2. The third rectangle is forced.
sets=[set(x) for x in it.combinations(range(8),4) if 0 in x]
full=set(range(8))
count=0
for s,t in it.combinations(sets,2):
    if min(len(s^t),8-len(s^t))<4:continue
    assert len(s&t)==2
    u=s^t
    assert s&u==(full-t)&u and t&u==(full-s)&u
    assert s-u==t-u and (full-t)-u==(full-s)-u
    count+=1
print('Cuts',len(sets),'surviving pairs before phase contradiction',count)
assert len(sets)==35 and count==315 and b[8]-len(sets)==6
print('All exact finite checks passed. AME existence remains undecided.')
h = [F(0),F(0),F(1,60),F(-1,10),F(1)]
for j in range(9):
    assert sum(h[r]*comb(j,r)*comb(8-j,4-r) for r in range(5))/70 == F(g(j),1120)
assert sum(h[r]*comb(4,r)*3**(4-r) for r in range(5))/256 == cap
assert (F(1,256)-cap)/(1+max(h)-min(h)) == F(1,1792)
print('Trace distance obstruction for support <= 511: at least 1/1792')
