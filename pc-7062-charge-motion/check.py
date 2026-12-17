"""Finite replay for the charge model. Uses Python 3 and NumPy."""
import numpy as np
from itertools import product
from fractions import Fraction as F

def bond(t):
    # In order 00, 01, 10, 11 with the two one-charge spaces identified by U.
    v = np.array([0.,1.,-t,0.])
    return np.diag([0.,0.,0.,1.]) + np.outer(v,v)/(1+t*t)

def small_matrices():
    q = np.diag([0.,1.])
    qx, qy = np.kron(q,np.eye(2)), np.kron(np.eye(2),q)
    for t in (0.125, 0.5, 0.9, 1.0):
        h = bond(t)
        R = np.eye(4) - h
        assert np.linalg.norm(R@h) < 1e-13
        assert np.linalg.norm(qx@qy@R) < 1e-13
        assert np.linalg.norm(R@(qy-t*t*qx)@R) < 1e-13
        assert np.linalg.eigvalsh(h-(1-t)/(1+t*t)*(qy-t*qx)).min() > -1e-13
        a,b = np.kron(h,np.eye(2)),np.kron(np.eye(2),h)
        assert np.linalg.norm(a@b-b@a) > 0.01
    print("Local projector, exclusion, ratio, gap inequality and noncommutation passed.")

def masks(L):
    # Pauli masks on horizontal and vertical outgoing edges. Coordinates mod L.
    def edge(x,y,s):
        return 1 << (2*((y % L)*L+(x % L))+s)
    S, P = {}, {}
    for x,y in product(range(L),repeat=2):
        S[x,y] = edge(x,y,0)|edge(x-1,y,0)|edge(x,y,1)|edge(x,y-1,1)
        P[x,y] = edge(x,y,0)|edge(x+1,y,1)|edge(x,y+1,0)|edge(x,y,1)
    def odd(a,b):
        return bin(a&b).count("1") % 2
    assert all(not odd(a,b) for a in S.values() for b in P.values())
    for (x,y),s in S.items():
        for i in (0,1):
            end = {(x,y), ((x+1-i)%L,(y+i)%L)}
            z = edge(x,y,i)
            xop = edge(x+1-i,y+i,1-i)
            assert {j for j,m in S.items() if odd(m,z)} == end
            assert {j for j,m in P.items() if odd(m,xop)} == end
    def rank(rows):
        basis = {}
        for a in rows:
            while a:
                j = a.bit_length()
                if j in basis:
                    a ^= basis[j]
                else:
                    basis[j] = a
                    break
        return len(basis)
    assert rank(S.values()) == rank(P.values()) == L**2-1
    print("Torus", L, "star/plaquette masks, endpoint flips and binary ranks passed.")

def diamond(m):
    return [(x,y) for x in range(-m,m+1)
            for y in range(-m,m+1) if abs(x)+abs(y) <= m]

def connected(t, r, ell):
    # Exact matrix elements in the orthogonal string basis including an exterior anchor.
    M = r+ell+3
    coeff = {(x,y): t**(x+M) for x,y in diamond(M)}
    for (x,y),a in coeff.items():
        for dest,rate in [((x+1,y),t),((x,y+1),1)]:
            if dest in coeff:
                assert coeff[dest] == rate*a
    prob = {k:a*a for k,a in coeff.items()}
    mass = sum(prob.values())
    if r == 1:
        assert prob[0,0]/mass >= (1-t*t)**2*t**(2*M)/(1+t*t)
    assert sum(prob[k] for k in diamond(r+3))/mass <= t**(2*ell)

def kernel_count(L, transverse, t):
    # Impose bond terms directly in an open 2 by L patch of binary syndromes.
    n = 2*L
    dim = 2**n
    H = np.zeros((dim,dim))
    for i in range(n):
        for step in ([1] if i%L != L-1 else []) + ([L] if transverse and i<L else []):
            h = bond(t if step == 1 else 1.0)
            for s in range(dim):
                if s & ((1<<i)|(1<<(i+step))):
                    continue
                ix = [s, s|(1<<(i+step)), s|(1<<i), s|(1<<i)|(1<<(i+step))]
                H[np.ix_(ix,ix)] += h
    vals = np.linalg.eigvalsh(H)
    assert vals.min() > -1.e-12
    return int((vals<1.e-11).sum())

small_matrices()
for L in (4,5,8):
    masks(L)
for L in (2,3,4):
    dims = [kernel_count(L, flag, 0.5) for flag in (False, True)]
    assert dims == [4,2]
    print("Open syndrome patch 2 x",L,"kernel dimensions, rows and connected:",*dims)
for t in [F(1,3), F(1,2), F(4,5)]:
    for r,ell in product((1,3,9),(0,2,6,9)):
        connected(t,r,ell)
print("Exact string amplitude and diamond bounds: 36 cases.")
t = 0.8
ell = 6
p = (1-t*t)*t**(2*(ell+4))
for r in (1,100,1000,10000):
    print(f'Rows at buffer {ell}, r={r}, detection lower bound {1-(1-p)**(2*r-1):.9f}')
print("The patch calculation uses one species. Uniform estimates are analytical.")
