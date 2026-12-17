"""Exact entangled-cell and negative controls. Local Hilbert dimension two."""
from fractions import Fraction as F
from math import comb

n=5
dim=2**n
psi=[F((j**2+3*j+1)%19-8) for j in range(dim)]
norm=sum(x*x for x in psi)
assert psi[0]*psi[3]!=psi[1]*psi[2]
def rotate(v,i):
    w=v.copy()
    for a in range(dim):
        b=a | (1<<i)
        if a==b:
            continue
        w[a]=(3*v[a]-4*v[b])/5
        w[b]=(4*v[a]+3*v[b])/5
    return w
def energy(mask,triple):
    v=psi.copy()
    for i in range(n):
        if mask>>i & 1:
            v=rotate(v,i)
    assert sum(z*z for z in v)==norm
    e=0
    for j,z in enumerate(v):
        # Pauli X terms and diagonal pair energies, optionally a three-body term.
        e+=sum((i+1)*z*v[j^(1<<i)] for i in range(n))
        e+=z*z*sum((i+1)*(k+3) for i in range(n) for k in range(i) if j>>i & j>>k & 1)
        if triple and (j&7)==7:
            e+=z*z
    return e/norm
for triple in [False,True]:
    y=[energy(mask,triple) for mask in range(dim)]
    c=[F(0)]*(n+1)
    for mask,e in enumerate(y):
        k=bin(mask).count('1')
        for r in range(k,n+1):
            c[r]+=e*comb(n-k,r-k)*(-1)**(r-k)
    assert c[1]==sum(y[1<<i]-y[0] for i in range(n))
    assert c[2] and bool(c[3])==triple and not any(c[4:])
    # Activating every cell with a single common flag gives the wrong slope.
    assert y[-1]-y[0]!=c[1]
    print('three-body term',triple,'slope',c[1],'cubic coefficient',c[3])
print('both negative controls distinguished')
