"""Numerical stress tests. Exact scalar bounds are in the two independent covers."""
import itertools as it
import json
from pathlib import Path
import numpy as np

rng=np.random.default_rng(912025)
def norm2(x):
    return np.vdot(x,x).real
def demand(x):
    assert np.max(np.abs(x))<5e-9
def ms(x):
    M=np.zeros((4,4),complex)
    for i,j in it.combinations(range(4),2):
        l,m=sorted(set(range(4))-{i,j})
        M[i,j]=M[j,i]=2*x[l]*x[m]
    return M
def perm(x):
    return sum(np.prod(x[range(4),p]) for p in it.permutations(range(4)))
def check(U):
    A=U[:4]
    B=U[4:]
    demand(U.conj().T @ U-np.eye(4))
    G=A.conj().T @ A
    f=np.sqrt(3*np.linalg.det(G).real)/4
    k=1.5/np.sqrt(f)
    total=0
    for x in B:
        r=4*np.sqrt(abs(np.prod(x)))
        t=norm2(x)
        M=ms(x)
        Q=A @ M @ A.T
        for i in range(4):
            for j in range(i,4):
                demand(perm(np.stack([A[i],A[j],x,x]))-Q[i,j])
        lam=f*r*r
        demand(Q @ Q.conj().T-lam*np.eye(4))
        demand(M @ G.T @ M.conj().T-lam*np.linalg.inv(G))
        m=(x @ np.linalg.inv(G) @ x.conj()).real
        assert m+1e-9>=k*r
        assert lam*np.trace(np.linalg.inv(G)).real+2.25*r**3<=3*t*t+1e-9
        demand(np.diag(Q))
        assert any(abs(Q[0,i])+abs(Q[l,j])<1e-9 for i,l,j in [(1,2,3),(2,1,3),(3,1,2)])
        demand(norm2(Q)/4-lam)
        total+=lam
    return total
d=json.loads((Path(__file__).parent/'submission'/'circuit.json').read_text())
root=np.sqrt(2)+np.sqrt(3)
def val(p):
    return sum(c*root**j for j,c in enumerate(p))/d['denominator']
U=np.array([[val(a)+1j*val(b) for a,b in row] for row in d['matrix']])
demand(check(U)-1/9)
assert abs(2*check(U)-1/9)>.1
for m in [1,2,3,5,9,17]:
    for j in range(20):
        s=rng.normal(size=m)+1j*rng.normal(size=m)
        s/=np.linalg.norm(s)
        V=np.vstack([U[:4],s[:,None]*U[4]])
        V*=np.exp(1j*rng.random(4)*6.28)
        V*=np.exp(1j*rng.random((4+m,1))*6.28)
        demand(check(V)-np.sum(abs(s)**4)/9)
print('Witness, repeated-row factorial mutation and 120 phase/splitting tests passed.')
# Unequal magnitudes: design a successful bunched row by rescaling the
# retained columns and completing the positive semidefinite deficit.
for j in range(100):
    q=rng.uniform(.25,1,4)
    x=U[4]*q
    A=U[:4]*q
    V=np.vstack([A,x,np.diag(np.sqrt(1-q*q))])
    demand(V.conj().T @ V-np.eye(4))
    demand(A @ ms(x) @ A.T-np.prod(q)*(U[:4] @ ms(U[4]) @ U[:4].T))
    G=A.conj().T @ A
    r=4*np.sqrt(abs(np.prod(x)))
    f=np.sqrt(3*np.linalg.det(G).real)/4
    demand(f*r*r-np.prod(q)**2/9)
    assert (x @ np.linalg.inv(G) @ x.conj()).real+1e-9>=1.5*r/np.sqrt(f)
print('100 unequal-modulus successes passed. Reflection restricted to equal moduli.')
for j in range(10000):
    a=rng.uniform(.025,.31)
    g=rng.uniform(a,1,3)
    y=np.prod(g)
    k=(27/(a*y))**.25
    if y<=a or k*y<=1 or a*k>1:
        continue
    L=1-a
    B=1-y
    u=1/(a*k)
    v=1/(y*k)
    beta=max(v*v,1-(1-v)*(y-a)**2/(B*(L*(u-1)+B*(1-v))))
    delta=max(0,beta-v*v)*B*L*(u-1)/(1-v)
    rho=rng.uniform(0,B)
    z0=rho*(1-v)/(L*(u-1)+rho*(1-v))
    for z in [0,1,z0,z0*rng.random(),z0+(1-z0)*rng.random()]:
        assert min(L*z+rho*(1-z),L*u*z+rho*v*(1-z))**2<=L*L*z+beta*rho*rho*(1-z)+1e-12
        assert min(L*z+rho*(1-z),L*u*z+rho*v*(1-z))**2<=(L*L+delta)*z+v*v*rho*rho*(1-z)+1e-12
print('Two-slope endpoint, switch and interior stress tests passed.')
