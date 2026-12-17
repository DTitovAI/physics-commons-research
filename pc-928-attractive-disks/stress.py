"""Regression tests on a finite graph and a direct radial quadrature, not DLR simulations."""
from itertools import combinations, product
from fractions import Fraction as F
from math import exp, pi

def parts(S):
    left=set(S)
    V=[]
    while left:
        group={left.pop()}
        old=set()
        while group!=old:
            old=group.copy()
            group.update(x for x in left if any(edge(x,y) for y in old))
            left-=group
        V.append(frozenset(group))
    return tuple(V)
def edge(x,y):
    return abs(x-y)==1 or {x,y} in ({0,3},{2,5})
def w(S):
    return 3**len(S)*5**sum(edge(i,j) for i,j in combinations(S,2))
def flip(A,B):
    # Red and blue can share a vertex in this finite test. Shared points stay shared.
    C=next((G for G in parts(A|B) if 0 in G),frozenset())
    if 6 in C: C=frozenset()
    return (A-C)|(B&C),(B-C)|(A&C)
all_sets=[frozenset(j for j in range(7) if (mask>>j)&1) for mask in range(128)]
W={s:w(s) for s in all_sets}
Z=sum(W.values())
for A,B in product(all_sets,repeat=2):
    C,D=flip(A,B)
    assert W[A]*W[B]==W[C]*W[D] and flip(C,D)==(A,B)
print("two-color component swap and involution:",128**2,"cases")
# Ensure a test can detect an illicit cut of a component.
A,B=frozenset({0,1}),frozenset()
assert W[A]*W[B]!=W[A-{0}]*W[B|{0}]
P={s:parts(s) for s in all_sets}
C=[s for s in all_sets if len(P[s])==1]
for x,y in combinations(C,2):
    joint=sum(W[s] for s in all_sets if x in P[s] and y in P[s])
    assert F(joint,Z)<=W[x]*W[y]
D=sum(W[s]*sum(2 for g in P[s] if len(g)==2) for s in all_sets)
I=0
for x,y in product(range(7),repeat=2):
    if edge(x,y):
        Fxy={x,y}|{z for z in range(7) if edge(z,x) or edge(z,y)}
        I+=w({x,y})*sum(W[s] for s in all_sets if not s&Fxy)
assert D==I and I>0 and I//2!=D
print("factorial bound and ordered dimer count passed")
for beta in [80,400,2000]:
    h=.01
    target=2*pi*((1-exp(-beta*h))/beta+(1-(1+beta*h)*exp(-beta*h))/beta**2)
    n=20000
    dx=h/n
    f=lambda x:2*pi*(1+x)*exp(-beta*x)
    direct=dx/3*sum((1 if i in (0,n) else 2 if i%2==0 else 4)*f(i*dx)
                     for i in range(n+1))
    assert abs(direct/target-1)<1e-10
print("dimer integral after removal of exp(beta): 3 Simpson checks passed")
# Sign of the surface vs bulk comparison when the side grows at fixed beta.
k=10
for L,sign in [(k**11,1),(k**13,-1)]:
    assert sign*(k**11*L-F(2,k)*L*L)>0
print("fixed-parameter bulk-error obstruction detected")
