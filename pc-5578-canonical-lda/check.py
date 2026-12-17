"""Exact finite diagnostics for the canonical LDA paper. Python standard library."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations
from math import comb

# powers of h in the smallest and largest density cost comparisons
L = F(-5,2)
V = 3*L-2
assert F(4,3)*V-2 == F(-44,3) > -15
assert F(4,3)*V-F(1,2) > -15
for power, vol, grad in [(F(4,3), F(4,9), F(1,3)), (F(5,3), F(8,9), F(2,3))]:
    assert (power-1+vol)*3/7 == grad
    assert 1-vol+(power-1+vol)/7 == 1-grad
    assert (V*vol-(1-grad))/grad >= -15
assert 4*L-2 >= -15
assert -1-L >= 1 and F(-3,2)-L == 1
assert 1-L-F(2,3) >= 1
assert 3*L+3 == F(-9,2)
print('discarded volume, fourth-gradient worst exponent', V, F(4,3)*V-2)
# M=h^s, t=h^(s/3), 0<=s<=3. The two ratios are affine in s on a log scale.
for s in [0,3]:
    t=F(s,3)
    B=-11+F(7,4)*s
    target=1+B-t
    e1=-1+3*L+s-target
    e2=-1+L+t+B-1-2*target
    print('density exponent',s,'terminal margin powers, first and second squared',e1,e2)
    assert e1>0 and e2>0
    if s==3:
        assert e1-F(1,3)<0  # the weaker distance square estimate needs a larger terminal ball
        assert e1-t<0      # omitting low-density smearing costs too much

# Varying two-sector laws, no repeated population pair, uneven probabilities.
pairs=[(0,5),(1,12),(2,6),(0,3),(3,11),(4,5)]
p=[F(1,4),F(1,2),F(2,3),F(2,5),F(3,10)]
p.append((-sum(x*(b-a) for x,(a,b) in zip(p,pairs)))%1)
total=sum(a+(b-a)*x for x,(a,b) in zip(p,pairs))
assert total.denominator==1
def endpoint_law(z):
    active=[i for i,x in enumerate(z) if 0<x<1]
    if len(active)<2:
        # The last unresolved law can have two counts and integer mean.
        if active:
            i=active[0]
            assert ((pairs[i][1]-pairs[i][0])*z[i]).denominator==1
        return {tuple(z):F(1)}
    i,j=active[:2]
    di,dj=[pairs[k][1]-pairs[k][0] for k in (i,j)]
    up=min(di*(1-z[i]),dj*z[j])
    down=min(di*z[i],dj*(1-z[j]))
    out=defaultdict(F)
    for step,prob in [(up,down/(up+down)),(-down,up/(up+down))]:
        a=list(z)
        a[i]+=step/di
        a[j]-=step/dj
        for v,q in endpoint_law(a).items():
            out[v]+=q*prob
    return out
law=endpoint_law(p)
n_remain=sum(any(0<x<1 for x in z)for z in law)
assert n_remain
print('terminal laws requiring canonical replacement',n_remain)
assert sum(law.values())==1
assert all(sum(a+(b-a)*x for x,(a,b) in zip(z,pairs))==total for z in law)
for i in range(len(p)):
    assert sum(q*z[i] for z,q in law.items())==p[i]
for i,j in combinations(range(len(p)),2):
    assert sum(q*z[i]*z[j] for z,q in law.items())<=p[i]*p[j]
print('count law',len(law),'outcomes, fixed total',total,'marginals exact')
for j in range(3,65):
    assert F(j-1,2*(2*j-1))<F(1,4)
# One explicit instance of the exponentially small rejection estimate.
j=160
d=1000000*j
bad=4*(d+2)*sum(comb(j,r)*comb(d-j,r) for r in range(3))
assert bad*2**100<comb(2*j,j)
print('complementary code union bound sample below 2^-100')
for h in [F(1,6),F(1,12),F(1,1000)]:
    a,b=F(5,3),F(2,7)
    rho=(1-h)*a+h*b
    assert (1-h)*a*a+h*b*b-rho*rho==(1-h)/h*(a-rho)**2
print('restoration coefficient exact, all finite checks passed')
