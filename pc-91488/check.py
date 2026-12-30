"""Exact finite checks of the identities in sections 1 and 4. Python 3."""
from fractions import Fraction as Q
from itertools import product
from math import gcd

def solve(rows, rhs):
    A = [list(row) + [y] for row, y in zip(rows, rhs)]
    for j in range(len(A)):
        i = next(i for i in range(j, len(A)) if A[i][j])
        A[i], A[j] = A[j], A[i]
        pivot = A[j][j]
        A[j] = [Q(z, pivot) for z in A[j]]
        for i, row in enumerate(A):
            if i != j and row[j]:
                A[i] = [x - row[j]*z for x,z in zip(row, A[j])]
    return [row[-1] for row in A]

def trial(L, weights):
    N = L**2
    G = list(product(range(L), repeat=2))
    dirs = [(1,0),(0,1),(-1,0),(0,-1)]
    states = [(x,s) for x in G for s in range(4)]
    edges = {(x,s): [((( (x[0]+a)%L,(x[1]+b)%L),e),
                         Q(weights[(e-s)%4],sum(weights)))
                        for e,(a,b) in enumerate(dirs)] for x,s in states}
    interior = states[4:]
    A = [[int(i == j)-dict(edges[i]).get(j,0) for j in interior] for i in interior]
    h, g = {i:Q(0) for i in states}, {i:Q(0) for i in states}
    h.update(zip(interior, solve(A,[1]*len(A))))
    g.update(zip(interior, solve(A,[2*h[i]-1 for i in interior])))
    a = [1+sum(p*h[j] for j,p in edges[i]) for i in states[:4]]
    assert sum(a) == 4*N
    second = sum(p*(1+2*h[j]+g[j]) for i in states[:4] for j,p in edges[i])/4
    delta = second/N**2-1
    assert sum(h.values())/(4*N*N) == (1-Q(1,N)+delta)/2
    energy = 0
    for i in states:
        x,s = i
        D = [(p,(h[j]-h[i]+1-(a[s] if x==(0,0) else 0))/N) for j,p in edges[i]]
        assert sum(p*v for p,v in D)==0
        energy += sum(p*v*v for p,v in D)/4
    assert energy == delta - sum((v/N-1)**2 for v in a)/4
    assert delta > Q(1,25600*4**4)
    print("L",L,"weights",weights,"variance/N^2",delta)

for size in (2,3,4):
    for weights in ((1,1,1,1),(101,3,2,1),(1,2,10000,3)):
        trial(size,weights)

count = 0
for L in range(2,21):
    for shift in range(1,L):
        h = L//gcd(shift,L)
        for m in range(20):
            r = [(i*i+17*i+m)%13 for i in range(L)]
            r[0] += 30
            total = sum(abs(r[i]-r[(i+shift)%L]) for i in range(L))
            assert h*total >= 2*(h*r[0]-sum(r))
            count += 1
assert 2*(8+2) == 20 and 4*16*400 == 25600 and 51200 <= 2**16
print("cyclic variation checks",count)
