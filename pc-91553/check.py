"""Rational Perron enclosures, then floating checks. Python 3.9+ with NumPy."""
from fractions import Fraction as F
from math import comb
from itertools import combinations
import numpy as np

def exact_mixed():
    T=30
    n=30*100
    K=[F(1)]
    for j in range(n):
        K.append(K[-1]*F(2*j+1,2*j+4))
    assert K[20]==F(comb(40,20),21*4**20)
    # K is decreasing and its tail starting at n telescopes.
    tail=2*(n+1)*K[n]
    assert sum(K[:n])+tail==2
    S=[sum(K[d or T:n:T])+tail/T for d in range(T)]
    unit=10**12
    lo=[int((x-K[n])*unit) for x in S]
    hi=[int((x+K[n])*unit)+1 for x in S]
    assert min(lo)>0
    def bounds(A):
        v=[1]*4
        def act(tab):
            return [sum(tab[(b-a)%T]*z for b,z in zip(A,v)) for a in A]
        for _ in range(60):
            w=act(lo)
            v=[1+x*unit//max(w) for x in w]
        return (min(F(t,d*unit) for t,d in zip(act(lo),v)),
                max(F(t,d*unit) for t,d in zip(act(hi),v)))
    A,B,C,D=[bounds([10,11+i,25+j,27]) for i,j in [(0,0),(1,0),(0,1),(1,1)]]
    assert A[0]*D[0]*100>B[1]*C[1]*101
    print('T=30, k=4, exact mixed product ratio > 101/100')

def roots(T):
    w=np.exp(2j*np.pi*np.arange(T)/T)
    w[0]=1
    coeff=np.fft.fft(2/(1+np.sqrt(1-w))-1).real/T
    assert min(coeff)>0 and abs(sum(coeff)-1)<1.e-12
    def r(A):
        A=np.asarray(A,dtype=int)
        return np.linalg.eigvals(coeff[(A[None,:]-A[:,None])%T]).real.max()
    return r

def scan():
    total=0
    for T in range(3,17):
        r=roots(T)
        for k in range(2,T):
            B=tuple(i*T//k for i in range(k))
            opt=r(B)
            for marks in combinations(range(1,T),k-1):
                A=(0,)+marks
                assert r(A)>=opt-1.e-10
                total+=1
    print('root-of-unity comparisons T=3..16, a mark at zero:',total)

def perturbation(k):
    # Completely monotone finite atomic kernel. Check both differentiation
    # formulas without numerical differentiation of a Perron vector.
    t=np.array([.04,.2,.6,1.7,4.])
    mu=np.array([.03,.08,.35,.5,2.])
    n=(np.arange(k)[None,:]-np.arange(k)[:,None])%k
    n[n==0]=k
    def mat(x,l=0):
        return sum(a*(-z)**l*np.exp(-z*(n+x[None,:]-x[:,None]))/
                   (-np.expm1(-k*z)) for z,a in zip(t,mu))
    x=np.arange(k)*0.
    M=mat(x)
    e=np.ones(k)
    J=np.outer(e,e)/k
    r=M[0].sum()
    H=np.linalg.inv(r*np.eye(k)-M+J)-J
    assert np.max(abs(H@(r*np.eye(k)-M)-(np.eye(k)-J)))<1.e-10
    b=np.sqrt(mu)*np.exp(-t/2)
    D=np.diag(np.exp(-t))+np.outer(b,b)/r
    ev,U=np.linalg.eigh(D)
    assert abs(ev[-1]-1)<1.e-10
    lam=ev[:-1]
    u=t*b/(-np.expm1(-t))
    c=((U[:,:-1].T@u)*(1-lam))**2
    a1=mat(x,1)
    a2=mat(x,2)
    I=np.eye(k)
    def diff(i):
        return I[i][None,:]-I[i][:,None]
    ai=a1*diff(0)
    for j in range(1,k):
        aj=a1*diff(j)
        mixed=(a2*diff(0)*diff(j)+ai@H@aj+aj@H@ai).sum()/(k*r)
        weight=np.sum(c*(lam**(j-1)+lam**(k-j-1))/(1-lam**k))/(k*r)
        assert mixed<0 and abs(mixed+weight)<1.e-11
    x=.017*np.sin(np.arange(k)*1.8)
    def f(x):return np.log(np.linalg.eigvals(mat(x)).real.max())
    M=mat(x)
    r=np.exp(f(x))
    v=np.linalg.eig(M)[1][:,np.argmax(np.linalg.eigvals(M).real)].real
    u=np.linalg.eig(M.T)[1][:,np.argmax(np.linalg.eigvals(M.T).real)].real
    u/=u.mean()
    v/=v.mean()
    R=np.linalg.solve(np.eye(k)-H@(M-r*I-(mat(x*0)-mat(x*0)[0].sum()*I)),H)
    for j in (1,k//2):
        ai,aj=mat(x,1)*diff(0),mat(x,1)*diff(j)
        ri,rj=u@ai@v/(u@v),u@aj@v/(u@v)
        ai=ai-ri*I
        aj=aj-rj*I
        calc=u@(mat(x,2)*diff(0)*diff(j)+ai@R@aj+aj@R@ai)@v/(r*(u@v))-ri*rj/r**2
        d=.0003
        num=sum(a*b*f(x+d*(a*I[0]+b*I[j])) for a in (-1,1) for b in (-1,1))/(4*d*d)
        assert abs(num-calc)<2.e-6

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    exact_mixed()
    scan()
    for k in (3,4,7,13,25,48):perturbation(k)
    print('central and perturbed Hessian tests passed for k=3,4,7,13,25,48')
