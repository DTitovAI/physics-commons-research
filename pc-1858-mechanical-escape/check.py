"""Checks independent of the proofs. Only the Python standard library is used."""
from math import asin, exp, sqrt, cosh, log, pi, sin

def action(r):
    c=r*pi/2
    return asin(c)/(c*sqrt(1-c*c)) if c else 1.

def half(B,r,h,n,flat=False):
    # Relative to a well at zero. The stress is h in barrier-work units.
    dx=2/n
    v=1/r
    flip=B*v*v/2
    q=J=A=R=0.
    for i in range(n):
        x=dx*(i+.5)
        u=(0 if flat else (pi/2)*sin(pi*x))-h/B
        dq=dx*B*u/(1-r*r*u*u)
        y=q+dq/2
        q+=dq
        dj=dx*(1/(v-u)+1/(v+u))*exp(-y)
        da=dx*flip*exp(y)/(v-u)
        R+=dx/(v-u)+da*(J+dj/2)
        A+=da
        J+=dj
    return 1/(1+A),R/(1+A),q

def both(B,r,h,n):
    p,d,q=half(B,r,h,n)
    g,e,t=half(B,r,-h,n)
    return (d+(1-p)*e)/(p+g-p*g),p/(p+g-p*g)

def center(B,r,n,s):
    # Direct backward equation for the Laplace transform at zero.
    # Even potential. Divide both half-sum and half-difference by exp(sQ/(2l)).
    dx=2/n
    q=J=0.
    M=1.
    C=B+s*r*r
    for i in range(n):
        u=(pi/2)*sin(pi*dx*(i+.5))
        dx0=dx/(1-r*r*u*u)
        dq=dx0*B*u
        y=q+dq/2
        q+=dq
        F=dx0*exp(-y); G=dx0*s*C*exp(y)
        mid=(J+F*M/2)/(1-F*G/4)
        J=2*mid-J
        M+=G*mid
    return 1/(M+s*r*J)

def run():
    n=12000
    for B in (1,3,12):
        p,d,q=half(B,.3,0,n,True)
        assert abs(d/p-(.6+2*B))<1.e-8
    print('flat crossing controls passed')
    for r in (.5,.2,.03):
        for B in (15,40,100):
            assert r*pi/2<1
            T,P=both(B,r,0,n)
            small=both(B,r,0,n//2)[0]
            assert abs(small/T-1)<.0001
            logerror=log(T*pi/2)-B*action(r)
            assert abs(logerror)<2/B
            assert abs(P-.5)<.0005
            for z in (.25,1.,3.):
                assert abs(center(B,r,n,z/T)-1/(1+z))<.0001
    print('9 mean-time grid checks and 27 Laplace-transform checks passed')
    for h in (.5,1.,2.):
        r=.01; B=100
        T,P=both(B,r,h,n)
        base=both(B,r,0,n)[0]
        assert abs(T*cosh(h)/base-1)<.05
        assert abs(P-1/(1+exp(-2*h)))<.02
    print('3 opposite-tilt tests passed')
    # With rho^2 B fixed, log of the time relative to the covariance law
    # tends to the cubic slope integral times rho^2 B.
    for j in (1,2,3):
        B=100.
        r=sqrt(j/B)
        T=both(B,r,0,n)[0]
        assert abs((log(T*pi/2)-B)/(j*pi**2/6)-1)<.11
    print('3 finite action-correction controls passed')
    for r in (.004,.002):
        assert abs((action(r)-1)/r**2-pi*pi/6)<.0001
    print('finite checks passed')

if __name__=='__main__':
    assert __debug__
    run()
