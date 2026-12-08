"""Numerical consistency tests only. Requires NumPy. No designs are optimized."""
import numpy as np
from math import sqrt, tanh, pi, atan
from random import Random

def vacuumY(q,tm):return 1/q if tm else q

def at_p(M,p,q,tm,delta,weights):
    # Transfer the input impedance upward through randomly interleaved layers.
    eps=1+9*M*M/(9+p*p+3*M**(-4/3)*p)
    y=vacuumY(q,tm)
    z=0.
    for e,h in weights:
        k=sqrt((eps-1)*e+q*q)
        yi=(eps if e else 1)/k if tm else k
        t=tanh(k*p*h)
        z=(z+t/yi)/(1+yi*z*t)
    T=2*y*z/(1+y*z)
    k=sqrt(eps-1+q*q)
    Tf=2*y/(y+(eps/k if tm else k)/tanh(p*k))
    B=Tf/sqrt(y)*(1+sqrt(1-q*q)/k/tanh(p*k))
    K=(eps-1)*B*sqrt(p*delta/(2*q*q))
    assert abs(T-Tf)<=K*sqrt(T)+1e-13
    return abs(T-Tf)/(K*sqrt(T))

def test_layers():
    rng=Random(1088)
    vals=[]
    for _ in range(800):
        M=10**rng.uniform(0,3)
        delta=10**rng.uniform(-9,-.01)
        w=[]
        for e,h in [(0,delta),(1,1-delta)]:
            g=[rng.random() for _ in range(5)]
            w.extend((e,h*t/sum(g)) for t in g)
        rng.shuffle(w)
        for tm in [False,True]:
            vals.append(at_p(M,10**rng.uniform(-1,1),rng.uniform(.31,1),tm,delta,w))
    print('Layered tests',len(vals),'largest error / RHS of (6)',round(max(vals),6))

def test_transform():
    # Direct Gauss integration of the finite part in (9), omega=3 sin(theta).
    x,w=np.polynomial.legendre.leggauss(160)
    th=(x+1)*pi/4
    for p in [.07,.3,1.,3.,10.,50.]:
        v=np.dot(w,3*np.cos(th)**2*2*p/(p*p+9*np.sin(th)**2))/4
        assert abs(v+p/3-sqrt(1+(p/3)**2))<1e-11
    print('Transform tests passed at 6 positive Laplace points')

def area(M,n):
    # Compute with a complex input admittance, independently of (rho-h)/(1-rho h).
    omega=1+(np.arange(n)+.5)/n
    eps=1+9*M**2/(9-omega**2-1j*omega*3*M**(-4/3))
    delta=M**-4
    x,w=np.polynomial.legendre.leggauss(8)
    res=0
    for q,c in zip(.75+.25*x,w/2):
        k=np.sqrt(eps-1+q*q)
        phase=omega*k*(1-delta)
        for tm in (False,True):
            yi=eps/k if tm else k
            y=vacuumY(q,tm)
            load=1j*yi/np.tan(phase)
            A=4*y*np.real(load)/np.abs(y+load)**2
            assert A.min()>=0 and A.max()<=1+1.e-12
            res+=.5*c*A.mean()
    return M*res

if __name__=='__main__':
    test_layers()
    test_transform()
    for M in [20,80,320,1280]:
        n=64*M
        a,b=area(M,n),area(M,2*n)
        print('M',M,'scaled planar absorption',round(float(b),6),'mesh difference',format(abs(a-b),'.2e'))
        assert abs(a-b)<.002
    print('These mesh comparisons illustrate the limit. They do not certify it.')
