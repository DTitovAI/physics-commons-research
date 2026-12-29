"""Verify a submeasure plus specified reserves against all 576 quantum entries."""
from pathlib import Path
from collections import Counter
import json
if not __debug__:raise RuntimeError("run with assertions")
data=json.loads(Path(__file__).with_name("reserve5000.json").read_text())
D=data['denominator']
assert type(D) is int and D>0
V=[(0,0,5),(5,0,0),(0,5,0),(3,0,4),(0,3,4),(-3,0,4),(0,-3,4),(4,0,3)]
assert all(sum(x*x for x in v)==25 for v in V)
def effect(v,i,conjugate):
    # Entries of 15*effect, in order 00,11,Re(01),Im(01). 0 is I/3.
    x,y,z=v
    return 5+i*z,5-i*z,i*x,i*y*(1 if conjugate else -1)
def born(a,b):
    # |psi> = (2|00> + |11>)/sqrt(5). Units 1/(5*15*15).
    return 4*a[0]*b[0]+a[1]*b[1]+4*(a[2]*b[2]-a[3]*b[3])
allweights=Counter()
Z=0
for w,left,right in data['entries']:
    assert type(w) is int and w>0 and len(left)==len(right)==len(V)
    assert all(type(t) is int and t in [-1,0,1] for t in left+right)
    for f,g in ((left,right),(right,left)):
        Z+=w
        for m,i in enumerate(f):
            for n,j in enumerate(g):
                allweights[m,n,i,j]+=w
rho=5000
reserve=Counter()
def block(w,f,g):
    for m,i in enumerate(f):
        for n,j in enumerate(g):
            reserve[m,n,i,j]+=w
npositive=0
for m,v in enumerate(V):
    for n,u in enumerate(V):
        for i in [-1,1]:
            for j in [-1,1]:
                if born(effect(v,i,False),effect(u,j,True))>0:
                    f,g=[0]*8,[0]*8
                    f[m],g[n]=i,j
                    block(1,f,g)
                    npositive+=1
assert npositive==252
for i in [-1,1]:
    block(13,[i]*8,[0]*8)
    block(13,[0]*8,[i]*8)
block(200,[0]*8,[0]*8)
assert Z*rho+504*D==D*rho
tested=zeros=0
for m,v in enumerate(V):
    for n,u in enumerate(V):
        for i in [-1,0,1]:
            for j in [-1,0,1]:
                B=born(effect(v,i,False),effect(u,j,True))
                assert B>=0 and (allweights[m,n,i,j]*rho+reserve[m,n,i,j]*D)*1125==B*D*rho
                zeros+=B==0
                tested+=1
assert tested==576
print(len(data['entries']),'pairs of local strategies, exchanged with equal weight')
print('entries verified:',tested,'exact zeros:',zeros,'max absolute difference: 0')
print('efficiency 2/3. Independent thinning by 99/100 gives 33/50.')

from fractions import Fraction as F
tau=F(1,rho)
eps=2*tau
c=F(3,5)
p=(1+c)*eps/9
W=eps**2/3
d=4*eps
zero=24*d**2*(1+c)/18
assert tau-2*p-W>=0
assert 2*p+3*W<=F(72,100)*tau and zero<=F(28,1000)*tau
single=c*eps/3
assert single==F(4,10)*tau
assert 13*tau-single-16*F(72,100)*tau>0
assert 252*F(72,100)+4*F(28,1000)+4*F(4,10)<200
print('residual mass',F(Z,D),'reserved',504*tau,'radius',eps)
print('extra in units tau per positive cell <=', (2*p+3*W)/tau, 'per zero cell <=',zero/tau)
print('fixed total and both single-sign budgets pass')
