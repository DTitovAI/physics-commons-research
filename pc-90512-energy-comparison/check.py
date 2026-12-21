"""Numerical stress tests of PC-90512. No quadrature is used in the proof."""
from math import pi, sin, cos, sqrt, prod, fsum, exp, cosh, sinh, acos, gamma

def binom(z,k):
    return prod((z-i)/(i+1) for i in range(k))

def test_coshes():
    # Sum the reflected and ascending contributions at both ends of the interval.
    err=0
    for x in (0.02,0.28,0.5,0.89,0.975):
        for u in (0.03,0.6,1,3):
            def h(z):
                y=1.
                out=[y]
                for k in range(1900):
                    y *= z*(k*k+u*u)/((k+1)*(k+.5))
                    out.append(y)
                return fsum(out)
            r=acos(2*x-1)
            val=(h(x)-exp(-pi*u)*h(1-x))/sinh(pi*u)
            err=max(err,abs(val-exp(-r*u)))
            assert abs(h(x)/cosh((pi-r)*u)-1)<2e-12
    assert err<1e-12
    print("two-end identity: 20 tests, max absolute error < 1e-12")

def coeff(D,b,j,s,t,N):
    # Direct angular integral after theta = (pi/2) z^4, not the two-end series.
    a=D/2-1
    B=[(-1)**(j-m)*binom(j+a,m)*binom(j+b,j-m) for m in range(j+1)]
    u,v,w=[],[],[]
    for i in range(N):
        z=(i+.5)/N
        th=(pi/2)*z**4
        si,co=sin(th),cos(th)
        P=fsum(x*co**(2*m)*si**(2*j-2*m) for m,x in enumerate(B))
        y=P*si**(D-1)*co**int(2*b+1)*2*pi*z**3/N
        u.append(y*th**(-s))
        v.append(y*th**(-t))
        w.append(y*si**(-t))
    return fsum(u),fsum(v),fsum(w)

def stress():
    cases=[("RP2",2,-.5,.25,.6),("RP3",3,-.5,.4,1.2),("CP3",6,0,1,2),
           ("HP2",8,1,1,2.5),("OP2",16,3,3,4),("RP7",7,-.5,2,2.05)]
    for name,D,b,s,t in cases:
        a=(t/s)*pi**(s-t)
        c=(t-s)/(t+2)/sqrt(2)/(t+2)**(t/2)
        for j in range(1,9):
            x,y,w=coeff(D,b,j,s,t,16384)
            assert min(x,y,w)>0 and (y-a*x)/w>c
        print(name,"degrees 1..8 passed")
    x,_,_=coeff(14,-.5,2,.4,.9,16384)
    assert x<0
    print("negative control RP14, s=0.4, degree 2 is negative")
    for n in range(1,16):
        for t in (.2,1.,3.,7.):
            h=(n-.5)**((t+1)/2)*gamma(n)**2/(gamma(n+.5)*gamma(n+t/2))
            assert h>1/sqrt(2)/(2+t)**(t/2)
    print("60 gamma comparison checks passed")

if __name__=="__main__":
    assert __debug__
    test_coshes()
    stress()
