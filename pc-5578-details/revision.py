"""Exact finite diagnostics for the 2298 revision. No continuum theorem is tested here."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
# A coordinate participates in three successive moves, with different partners.
p=tuple(map(F,['1/5','1/5','1/5','2/5']))
z=F(0)
def paths(x,w,hist):
    active=[i for i,t in enumerate(x) if 0<t<1]
    if len(active)<2:
        yield w,x,hist
        return
    i,j=active[:2]
    L=min(x[i],1-x[j]); H=min(x[j],1-x[i])
    for step,pr in [(-L,H/(L+H)),(H,L/(L+H))]:
        y=list(x);y[i]+=step;y[j]-=step
        yield from paths(tuple(y),w*pr,hist+[tuple(b-a for b,a in zip(y,x))])
P=list(paths(p,F(1),[]))
assert sum(w for w,x,h in P)==1
assert max(sum(r[0]!=0 for r in h) for w,x,h in P)==3
for i in range(4):
    assert sum(w*x[i] for w,x,h in P)==p[i]
    assert sum(w*(x[i]-p[i])**2 for w,x,h in P)==sum(w*r[i]**2 for w,x,h in P for r in h)
    for r,s in combinations(range(3),2):
        assert sum(w*h[r][i]*h[s][i] for w,x,h in P if s<len(h))==0
print('Projection martingale, including a three-move coordinate:',len(P),'paths')
# An actual banned neighborhood and a nonconstant pair cost
j=8
A=frozenset(range(2*j)); previous=frozenset(range(j))
den=comb(2*j,j); bad=0; T=V=0
def cost(S):return sum((x+1)*(y+1) for x,y in combinations(S,2))
for s in combinations(A,j):
    S=frozenset(s);C=A-S
    assert S|C==A and S.isdisjoint(C)
    v=cost(S)+cost(C);T+=v
    if min(len(S-previous),len(C-previous))<=2:bad+=1
    else: V+=v
assert bad==2*sum(comb(j,r)**2 for r in range(3))
assert F(T,2*den)==F(j-1,2*(2*j-1))*cost(A)
assert F(V,2*(den-bad))<=F(T,2*den)/(1-F(bad,den))
print('Exact occupations and rejection cost:',bad,'rejections out of',den)
# h exponents for the two ratios in (10) at M=h^3
assert F(3,2)+1-F(9,4)==F(1,4)
assert F(9,2)+3-F(21,4)==F(9,4)
assert 15020-16000==-980 and 1+3*(F(5,2)+16000)<50000
assert -50*F(5,3)-60*F(1,3)==-F(310,3)
print('Terminal, mesh and direct-energy exponents checked')
