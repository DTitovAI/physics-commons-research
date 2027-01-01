"""Exact strip inequalities and independent finite-mode consistency checks."""
from fractions import Fraction as F
from math import comb, sqrt
import numpy as np

def constants():
    x = F(3, 8)
    l, h = F(4633, 10000), F(4634, 10000)
    assert 2-2*l-5*l*l > 0 > 2-2*h-5*h*h
    assert x*F(27,16)/4 < F(2,5)**2
    assert ((2-l*l)**2*(h+F(1,2))+F(2,5))/x**2 < 25
    assert (13-F(64,41))**2 > 128 and 13-F(64,41)>0
    theta = (1-x)/(F(37,4)-x)
    assert theta == F(5,71)
    assert F(9,338)**5*F(999,1000)**142/25**132 > F(3,10**39)**5
    print("Exact strip constants OK. Finite deficit > 3e-39.")

def J(rho, a):
    # SLD definition in the output eigenbasis
    lam, U = np.linalg.eigh(rho)
    den = lam[:,None] + lam[None,:]
    vals = []
    for gen in [a.T-a,1j*(a.T+a)]:
        delta = U.conj().T @ (gen@rho-rho@gen) @ U
        mask = den>1.e-13
        vals.append(2*np.sum(abs(delta[mask])**2/den[mask]))
    return sum(vals)/8

def verify(state,p):
    q=1-p
    n=len(state)+1
    M=np.zeros((n,n),complex)
    for j,amp in enumerate(state):
        for k in range(j+1):
            M[k,j-k]=amp*sqrt(comb(j,k)*p**k*q**(j-k))
    a=np.diag(np.sqrt(np.arange(1,n)),1)
    D=a.T@a
    V=sqrt(q)*a.T@M-sqrt(p)*M@a
    T=(q*D@M-p*M@D)/sqrt(p*q)
    assert np.linalg.norm(a@V-sqrt(p)*T-sqrt(q)*M)<2.e-12
    assert abs(np.linalg.norm(V)-1) < 2.e-12
    B=M@M.conj().T
    E=M.T@M.conj()
    JB,JE=J(B,a),J(E,a)
    assert abs(q*JB+p*JE-1)<1.e-9
    if p<=0.5:
        assert JB<1+1.e-9
    # Check Jordan maximization and the pulled test
    lam,U=np.linalg.eigh(B)
    den=lam[:,None]+lam[None,:]
    rhs=U.conj().T@T@M.conj().T@U
    h=np.divide(rhs,den,out=np.zeros_like(rhs),where=den>1.e-13)
    X=U@h@U.conj().T
    def cost(x):
        return np.linalg.norm(x@M)**2+np.linalg.norm(x.conj().T@M)**2
    assert abs(cost(X)-np.vdot(X@M,T))<2.e-9
    assert abs(np.vdot(a.T@X@M,V)-sqrt(p)*cost(X))<2.e-9
    assert abs(np.linalg.norm(X.conj().T@a@M)**2-p/q*np.linalg.norm(X.conj().T@M@a.T)**2)<2.e-9
    return JB

if __name__=='__main__':
    constants()
    rng=np.random.default_rng(91213)
    count=0
    for m in range(1,11):
        for p in (0.1,0.35,0.5,0.65,0.9):
            for r in range(8):
                state=np.eye(m)[-1] if r==0 else rng.normal(size=m)+1j*rng.normal(size=m)
                verify(state/np.linalg.norm(state),p)
                count+=1
    print(count,"finite pure inputs and transmission pairs passed numerical tests.")
