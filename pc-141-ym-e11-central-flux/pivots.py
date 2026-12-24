"""Check triangular cube constraints over the integers and exhaust diagonal SU(3) tests."""
from itertools import product,combinations
from fractions import Fraction
from math import cos,pi,prod,exp
import json

# A k-cell is indexed by its base point and an increasing k-tuple of axes.
def pivots(L,k):
    n=len(L)
    if n<=k:return []
    A=L[:-1]
    e=n-1
    def extend(key,j,vertical):
        x,a=key
        return x+(j,),a+((e,) if vertical else ())
    def cells(r):
        for x in product(*(range(l)for l in A)):
            for a in combinations(range(e),r):yield x,a
    # Cubes in slice 0.
    out=[(extend(c,0,False),extend(f,0,False)) for c,f in pivots(A,k)]
    # All vertical cells away from the last seam.
    for j in range(L[-1]-1):
        out.extend((extend(f,j,True),extend(f,j+1,False)) for f in cells(k))
    # Vertical cells along the last seam.
    if k:
        j=L[-1]-1
        out.extend((extend(c,j,True),extend(f,j,True))for c,f in pivots(A,k-1))
    return out
def faces(L,c):
    x,a=c
    for j,i in enumerate(a):
        b=a[:j]+a[j+1:]
        y=list(x)
        y[i]=(y[i]+1)%L[i]
        yield (x,b),-(-1)**j
        yield (tuple(y),b),(-1)**j
def verify(L):
    w=pivots(L,2)
    V=prod(L)
    assert len(w)==3*(V-1)
    assert len({c for c,f in w})==len(w)
    remaining={f for c,f in w}
    assert len(remaining)==len(w)
    for c,f in w:
        d=dict(faces(L,c))
        assert abs(d[f])==1 and remaining.intersection(d)=={f}
        remaining.remove(f)
    assert not remaining
    return len(w)
def phase(u):
    return cos(2*pi*u)
def test(grid):
    trials=0
    beta_list=[0,.125,1,2,6,11]
    for i,j in product(range(grid),repeat=2):
        a,b=i/grid,j/grid
        for beta in beta_list:
            w=[exp(beta*(phase(a+z)+phase(b+z)+phase(-a-b+z))/3)for z in (0,1/3,2/3)]
            S=1+2*exp(-1.5*beta)
            assert max(w)*S<=sum(w)*(1+2e-14)
            if i==j==0:assert abs(max(w)*S/sum(w)-1)<1e-14
            trials+=1
    return trials
# Exact lower-tail comparison on a toy set of dependent triangular tests mod 3.
p=(Fraction(4,7),Fraction(2,7),Fraction(1,7))
a=[0]*4
b=[0]*4
for i,j,k in product(range(3),repeat=3):
    m=sum(v%3!=0 for v in (i-1,j+2*i,k-j+i))
    a[m]+=p[i]*p[j]*p[k]
    b[sum(v!=0 for v in (i,j,k))]+=p[i]*p[j]*p[k]
assert sum(a)==sum(b)==1
assert all(sum(a[:j])<=sum(b[:j]) for j in range(1,5))
print(json.dumps(dict(cube_pivots={str(L):verify(L) for L in
    [(2,2,2,2),(2,3,4,5),(4,4,4,4),(6,6,6,6),(4,6,8,10)]},
    su3_tests=test(39),dependent=[str(x)for x in a],binomial=[str(x)for x in b]),sort_keys=True))
