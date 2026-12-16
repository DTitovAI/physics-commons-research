"""Disordered dimer, coexistence and loss-of-compactness diagnostics."""
from math import sin,pi,sqrt
import numpy as np
from check import I,symbols,roots,edge

rng=np.random.default_rng(1213)
for _ in range(1000):
    t=rng.uniform(0,2*pi)
    z=(rng.normal(size=2)+1j*rng.normal(size=2))*10**rng.uniform(-3,2)
    P,_,_=symbols(t,0)
    A=I-2*P
    w=1+rng.uniform()*sin(t)**4
    h=10**rng.uniform(-2,5)*sin(t)**4
    plus=(I-P)@z
    minus=P@z
    F=w*(A@z+h*(np.vdot(plus,plus)*plus-np.vdot(minus,minus)*minus))
    dot=np.vdot(w*A@z,F)
    target=w*w*(np.linalg.norm(z)**2+h*(np.linalg.norm(plus)**4+np.linalg.norm(minus)**4))
    assert abs(dot-target) <= 1e-10*target
    assert dot.real>=np.linalg.norm(z)**2*(1-1e-10)
    assert abs(np.vdot(z,F).imag)<=1e-10*target
print("1000 strong and weak disordered dimer tests passed")

# A detuned edge can have one or three roots. Count via samples instead of formulas.
for h in [.01,.5,1.,1.01,2.,16.,1e3]:
    for offset in [-.4,-.02,.017,.46]:
        grid=np.linspace(pi,2*pi,40001)
        y=np.cos(grid)*(1-h*np.sin(grid)**4)+offset*np.sin(grid)**2
        assert not np.any(y==0)
        rises=np.count_nonzero((y[:-1]<0)&(y[1:]>0))
        falls=np.count_nonzero((y[:-1]>0)&(y[1:]<0))
        assert rises-falls==1
print("28 detuned sampled sign counts passed")

# Fixed power coexistence on one copy, then orthogonal modes on different copies.
copies=5
n=41
w=rng.uniform(1,2,(copies,n-1))
lam=rng.uniform(0,100,(copies,n-1))
beta=2.
lam[:,0]=-beta
def block(a):
    z=a[:,1:]
    return w*z*(1+lam*abs(z)**2)
for p in [.5,1.,30.]:
    for phi in np.arange(16)*2*pi/16:
        family=[]
        for j in range(copies):
            a=np.zeros((copies,n),complex)
            a[j,:2]=sqrt(p-1/beta),np.exp(1j*phi)/sqrt(beta)
            assert np.linalg.norm(block(a))<1e-10
            family.append(a.ravel())
            b=np.zeros_like(a)
            b[j,0]=sqrt(p)
            assert np.linalg.norm(block(b))==0
        M=np.array(family)
        np.testing.assert_allclose(M@M.conj().T,p*np.eye(copies),atol=1e-11)
print("Coexistence and orthogonal families passed for 5 copies, 3 powers and 16 phases")

lam[:]=-beta
seq=[]
for j in range(1,n):
    a=np.zeros((copies,n),complex)
    a[0,j]=1/sqrt(beta)
    assert np.linalg.norm(block(a))<1e-11
    seq.append(a.ravel()*sqrt(beta))
M=np.asarray(seq)
np.testing.assert_allclose(M@M.conj().T,np.eye(n-1),atol=1e-12)
print("40 recentered exact profiles in the example violating bulk exclusion")
