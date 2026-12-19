"""Finite cross-check of the two-qubit plane statement. Gaussian integers stay small."""
import itertools as it
if not __debug__:raise RuntimeError('enable assertions')
def pauli(x,z):
    flip=1j**((x&z).bit_count())
    return tuple(tuple(int(a==b^x)*flip*(-1)**((z&b).bit_count()) for b in range(4)) for a in range(4))
def mv(A,v):return tuple(sum(x*y for x,y in zip(r,v)) for r in A)
def prod(A,B):return tuple(mv(tuple(zip(*B)),r) for r in A)
def ray(x):
    c=next(z for z in x if z)
    return tuple(z/c for z in x)
I=pauli(0,0)
P=[pauli(x,z) for x,z in it.product(range(4),repeat=2) if x or z]
U={(1,0,0,1j),(1,1,1,-1),(1,1j,1j,1)}
assert not any(all(mv(A,v)==tuple(t*x for x in v) for v in U) for A in P for t in (-1,1))
states=set()
for A,B in it.combinations(P,2):
    C=prod(A,B)
    if C!=prod(B,A):continue
    for p,q in it.product([-1,1],repeat=2):
        rows=[tuple(I[i][j]+p*A[i][j]+q*B[i][j]+p*q*C[i][j] for j in range(4)) for i in range(4)]
        states.add(ray(next(c for c in zip(*rows) if any(c))))
assert len(states)==60
assert {v for v in states if v[1]==v[2] and v[3]==1j*v[0]-(1+1j)*v[1]}==U
print('60 rays, 3 in the plane, 0 common signed nonidentity Paulis')
