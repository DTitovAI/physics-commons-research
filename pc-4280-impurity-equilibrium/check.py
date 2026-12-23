"""Recompute the exact finite metric certificates and run independent consistency tests. Python 3 with NumPy, assertions enabled."""
assert __debug__
import numpy as np
from math import pi,atan,sqrt
def blocks(g,U,q):
    def pc(x):return bin(x).count('1')
    def op(s,j):return 1-2*(pc(s&((1<<j)-1))%2)
    H=np.zeros((256,256),complex)
    G={}
    for s in range(256):
        x=s%16
        y=s>>4
        d=x^y
        G.setdefault(min(d,d^15),[]).append(s)
        H[s,s]=-pc(y)
        if pc(x)%2:
            H[s^15,s]=-0.5j*U*(-1)**sum(3-j for j in range(4) if (x>>j)&1)
        for j in range(4):
            p=1<<j
            r=p<<4
            h=p|r
            if s&p and not s&r:
                H[s^h,s]=g*op(s,j)*op(s^p,j+4)
            if s&r:
                H[s^h,s]=-g*op(s,j+4)*op(s^r,j)*(1j*q if s&p else 1)
    assert not np.any(H[:,0])
    for key,ss in G.items():
        assert not H[np.ix_(list(set(range(256))-set(ss)),ss)].any()
        ss=[s for s in ss if s]
        yield np.array(ss),H[np.ix_(ss,ss)]
def makeP(A,delta):
    m=len(A)
    I=np.eye(m)
    T=np.block([[A, delta**2*I],[-I, -A.conj().T]])
    v,V=np.linalg.eig(T)
    assert sum(v.real<0)==m
    V=V[:,v.real<0]
    P=V[m:] @ np.linalg.inv(V[:m])
    return (P+P.conj().T)*.5
# All certificate inequalities below are verified over integers.
# A4 is the exact integral realification of four times the complex block.
def realify(B):
    return np.block([[B.real,-B.imag],[B.imag,B.real]])
def positive(F):
    # Leading principal minors by symmetric fraction-free elimination
    h=F.tolist()
    n=len(h)
    assert all(len(x)==n for x in h)
    assert all(type(h[i][j]) is int and h[i][j]==h[j][i] for i in range(n) for j in range(n))
    previous=1
    for i in range(n):
        d=h[i][i]
        if d<=0: raise ArithmeticError(('nonpositive pivot at',i))
        for j in range(i+1,n):
            for k in range(j,n):
                val,rem=divmod(d*h[j][k]-h[i][j]*h[i][k],previous)
                assert rem==0
                h[j][k]=val
        previous=d
def verify():
    S=10**6
    done=[]
    for ss,A in blocks(1,4,0.25):
        P=makeP(A,0.24)
        D4=4*realify(A)
        assert np.array_equal(np.rint(D4),D4)
        A4=D4.astype(np.int64).astype(object)
        R=np.rint(S*realify(P)).astype(np.int64).astype(object)
        I=np.eye(len(R),dtype=np.int64).astype(object)
        positive(R)
        positive(-400*S*(R @ A4+A4.T @ R)-1600*S*S*I-81*(R @ R))
        done.extend(ss.tolist())
    assert sorted(done)==list(range(1,256))
    print('PASS: all 255 nonscalar core directions, 8 exact positive metrics and 8 strict dissipation inequalities')

verify()
def annihilator(n,j):
    a=np.zeros((1<<n,1<<n),complex)
    for s in range(1<<n):
        if (s>>j)&1:
            a[s^(1<<j),s]=(-1)**bin(s&((1<<j)-1)).count('1')
    return a

def finite_check():
    # Compare every column of the microscopic Heisenberg derivation with
    # the normal-ordered exterior formula. No damping in this finite test.
    d=[annihilator(4,j) for j in range(4)]
    eye=np.eye(16)
    n=[a.T @ a for a in d]
    energies=[0.7,-1.3]
    beta=2*atan(.25)
    H=4*(n[0]-.5*eye) @ (n[1]-.5*eye)
    for j in range(2):
        H+=energies[j]*n[j+2]+d[j].T @ d[j+2]+d[j+2].T @ d[j]
    w=[]
    for j,a in enumerate(d):
        x=a+a.T
        y=1j*(a.T-a)
        w.extend([x,y] if j<2 else [y,-x])
    basis=[eye.astype(complex)]
    for z in w:basis.extend([m @ z for m in basis])
    M=np.array(basis)
    direct=M.reshape(256,-1).conj() @ (1j*(H @ M-M @ H)).reshape(256,-1).T/16
    b=[annihilator(8,j) for j in range(8)]
    D=np.zeros_like(direct)
    # Dot Hamiltonian alone
    Hd=4*(n[0]-.5*eye) @ (n[1]-.5*eye)
    L=M.reshape(256,-1).conj() @ (1j*(Hd @ M-M @ Hd)).reshape(256,-1).T/16
    for j,e in enumerate(energies):
        a,c=b[4+2*j:6+2*j]
        f=1j*np.tanh(beta*e/2)
        D+=f*(c @ a)
        L+=e*(c.T @ a-a.T @ c)+f*(c @ b[2*j]-a @ b[2*j+1])
    for a,c in zip(b[:4],b[4:]):
        L+=c.T @ a-a.T @ c
    W=np.eye(256)+D+.5*D @ D
    assert np.max(abs(W @ direct - L @ W))<1.e-11
    # Independently assemble finite core with the pole contribution.
    T=M.reshape(256,-1).conj() @ (1j*(Hd @ M-M @ Hd)).reshape(256,-1).T/16
    for a,c in zip(b[:4],b[4:]):
        T+=c.T @ a-a.T @ c-.25j*(a @ c)-c.T @ c
    for s,A in blocks(1,4,.25):
        assert np.max(abs(T[np.ix_(s,s)]-A))<1.e-11
    print("PASS: direct four-mode derivation, thermal Wick signs and independently assembled core")

def tail_check():
    from fractions import Fraction as F
    # beta < 1/2 and pi > 3.14 give nu_0-3/2 > 4.78
    assert 2*5*F(478,100)>25+F(1600,81)
    beta=2*atan(.25)
    nu=(2*np.arange(100000)+1)*pi/beta
    weights=(4/beta)/(nu**2-1)
    assert np.all(weights>0)
    assert 0<.25-sum(weights)<1.e-6
    # Transform at p>0 by the sine kernel, independent integral by quadrature
    x,w=np.polynomial.legendre.leggauss(100)
    v=(x+1)*pi/4
    e=np.tan(v)
    for p in (.4,1.,2.,7.):
        integral=.5*sum(w*np.tanh(beta*e/2)*e/(p*p+e*e))
        series=.25/(p+1)-sum(weights/(p+nu))
        assert abs(integral-series)<2.e-9
    print("PASS: strict rational feedback margin and four independent Laplace-kernel comparisons")
finite_check()
tail_check()
