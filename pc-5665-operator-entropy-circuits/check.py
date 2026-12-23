"""Finite checks. Run with Python 3 and NumPy. No simulation to asymptotic times."""
import math
from itertools import product
import numpy as np

def gf2(rows):
    piv = {}
    for x in rows:
        while x:
            j = x.bit_length()-1
            if j not in piv:
                piv[j] = x
                break
            x ^= piv[j]
    return len(piv)

# The four shifted diagonals across the cut have symbol (1,z)^T (1,z).
# Compare real-space collisions before truncation with square sections.
def rank_test(t):
    physical = [0]*(2*t)
    trunc = [0]*(2*t)
    for i in range(t):
        for u, v in product(range(2), repeat=2):
            physical[2*i+u] ^= 1 << (2*(i+u+v)+v)
            if i+u+v<t:
                trunc[2*i+u] ^= 1 << (2*(i+u+v)+v)
    assert gf2(physical)==t+1
    assert gf2(trunc)==t
    if t<=2:
        phases=np.array([[(-1)**sum(((x>>i)&1)*bin(y & row).count("1")
                                  for i,row in enumerate(trunc))
                         for y in range(1<<(2*t))] for x in range(1<<(2*t))])
        s=np.linalg.svd(phases/np.linalg.norm(phases),compute_uv=False)**2
        assert np.allclose(s[:2**t],2.**(-t)) and np.max(s[2**t:])<1.e-12

for t in range(1,101):
    rank_test(t)
print("PASS: four overlapping diagonals, translated ranks through 100, small spectra")

X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
I=np.eye(2)
def rot(a,P):
    return np.cos(a)*np.eye(P.shape[0])+1j*np.sin(a)*P
P=np.kron(Z,I)
Q=np.kron(Y,X)
R=1j*P @ Q
S=-np.kron(X,Y)
assert np.allclose(R,np.kron(X,X))
assert np.allclose(1j*R @ S,np.kron(I,Z))
b=math.asin(1/64)
assert math.expm1(12*b)<1
def angles(t):
    a=math.asin(64*math.sin(t))/2
    d=math.atan2(math.sin(b)*math.cos(2*a),math.cos(b))/2
    return a,d
def build(t,T,axes):
    if not axes:
        return rot(t,T)
    A=axes[-1]
    a,d=angles(t)
    M=build(a,T,axes[:-1])
    U=rot(-d,A)
    return U @ M @ rot(b,A) @ M.conj().T @ U
for u in [-1.e-4,1.e-6,1.e-5,1.e-4]:
    M=build(u,P,[Q,S])
    assert np.linalg.norm(M-rot(u,np.kron(I,Z)))<2.e-14

for r in range(1,26):
    t=math.ldexp(math.pi/8,-32*r)
    D=1
    for k in range(4*(r-1)):
        a,d=angles(t)
        assert abs(d)<=b and abs(a)<=64*abs(t)
        t=a
        D=2*D+3
    assert abs(t)<=2.**(-8*r) and D==4*2**(4*(r-1))-3
print("PASS: signed two-step Pauli transfer, echo angles and word counts")

for d in (1,2,3,4):
    for r in range(1,6):
        vec=[v for v in product(range(-r,r+1),repeat=d)
             if sum(map(abs,v))<=r and v[0]>0]
        def ball(n):
            return sum(2**k*math.comb(n,k)*math.comb(r,k) for k in range(n+1))
        assert 2*len(vec)==ball(d)-ball(d-1)
for r in range(1,7):
    h=np.array(list(product((-1,1),repeat=r)))
    U=np.exp(1j*math.pi/4*(h @ h.T))/(2**r)
    assert np.allclose(U @ U.conj().T,np.eye(2**r)/2**r)
print("PASS: half-ball counts in dimensions 1 to 4 and flat spectra for 1 to 6 pairs")
