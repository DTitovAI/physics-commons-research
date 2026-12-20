"""Small exterior-space and exact scalar checks. Needs NumPy."""
from itertools import combinations, product
from fractions import Fraction as F
import numpy as np
from functools import lru_cache

for p,q,r in product((F(0),F(1)),repeat=3):
    z=[p,q,r]
    b=1-sum(z)
    for i in range(3):
        a,j,k=z[i],z[(i+1)%3],z[(i+2)%3]
        b+=j*k+((9-8*a)*j*k+(1+8*a)*(1-j)*(1-k))/6
    assert b==F(3,2)
print("Gaussian residual at Boolean vertices: 3/2 (8/8)")
def bound(m,k):
    return F(k*(m-k+1),m)
for m in range(3,55):
    for k in range(2,m):
        x,a,b=bound(m,k),bound(m-1,k),bound(m-1,k-1)
        assert x>a
        for t in [0,1,F(1,m),F(2,7)]:
            assert (x-(1-t)*a)*(x-(1-t)*b)-x*t==a*b*(t-F(1,m))**2
print("pair induction determinant: verified through 54 modes")
rng=np.random.default_rng(90472)
def rand(n):
    a=rng.normal(size=n)+1j*rng.normal(size=n)
    return a/np.linalg.norm(a)
@lru_cache(None)
def det(d,k):return list(combinations(range(d),k))
@lru_cache(None)
def idx(d,k):return {t:i for i,t in enumerate(det(d,k))}
def op(d,k,f,l):
    y=np.zeros((len(det(d,l+k)),len(det(d,l))),complex)
    for I,c in zip(det(d,k),f):
        if c==0:continue
        for b,J in enumerate(det(d,l)):
            if set(I).intersection(J):continue
            a=idx(d,k+l)[tuple(sorted(I+J))]
            y[a,b]=(-1)**sum(i>j for i in I for j in J)*c
    return y
def hs(A):return A.conj().T @ A
def hs2(A):return A @ A.conj().T
def test(d,k):
    h=rand(len(det(d,3)))
    lhs=hs(op(d,3,h,k))+hs2(op(d,3,h,k-3))
    pairs=np.array([op(d,1,e,2).conj().T @ h for e in np.eye(d)])
    rho=pairs @ pairs.conj().T
    cs=np.array([op(d,1,e,k-1) for e in np.eye(d)])
    rhs=np.eye(len(det(d,k)),dtype=complex)
    rhs-=np.einsum("ij,ixz,jyz->xy",rho,cs,cs.conj(),optimize=True)
    rhs+=sum(hs2(op(d,2,w,k-2)) for w in pairs)
    err=np.max(np.abs(lhs-rhs))
    assert err<1e-11
    g=rand(len(det(d,2)))
    g-=np.linalg.lstsq(pairs.T,g,rcond=None)[0] @ pairs
    g/=np.linalg.norm(g)
    assert np.linalg.norm(pairs.conj() @ g)<1e-11
    assert np.linalg.eigvalsh(pairs.T @ pairs.conj()+np.outer(g,g.conj()))[-1]<1+1e-11
    return err
err=max(test(d,k) for d,k in ((6,3),(7,3),(8,4),(9,5)) for _ in range(3))
print("complex CAR identity and orthogonal pair budget: 12 cases, residual < 1e-11")
for p,q in [(2,2),(2,3),(3,2),(3,3)]:
    d=2*(p+q)
    h=np.zeros(len(det(d,3)),complex)
    for j in range(2,d,2):h[idx(d,3)[(0,j,j+1)]]=1/(p+q-1)**.5
    a=op(d,3,h,2*p-1)
    lam=np.linalg.norm(a,ord=2)**2
    assert abs(lam-p*q/(p+q-1))<1e-11
    print("pair state",p,q,"squared wedge norm",F(p*q,p+q-1))
