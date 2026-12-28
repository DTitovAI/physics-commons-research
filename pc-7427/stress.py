"""Independent diagnostics for conventions in the proof. No capacity certification here."""
import math as m
import cmath as c
from fractions import Fraction as F

pi=m.pi
def kernel(b,t):
    return sum(c.exp(2j*pi*i*t/b) for i in range(-(b//2),b//2+1))/b

def explicit_cut_tests():
    # Exact circle frequencies, an input using both spectral edges, and a noninteger grid.
    worst=0
    for b in (7,19,33):
        for t in (.0001,.65,1.5,b-.3):
            z=kernel(b,t)
            worst=max(worst,abs(z-m.sin(pi*t)/(b*m.sin(pi*t/b))))
        assert abs(sum(abs(kernel(b,j+.4))**2 for j in range(b))-1)<1.e-10
    assert worst<1.e-10
    # Rational oversampling rho=5/7, length 45 turned into 63. Use point values of pure waves.
    n,M=45,63
    rho=n/M
    rows=[[sum(c.exp(2j*pi*f*(j/n-l/M)) for f in range(-22,23))/M
           for l in range(M)] for j in range(n)]
    err=max(abs(sum(z*c.exp(2j*pi*f*l/M) for l,z in enumerate(row))-
                (c.exp(2j*pi*f*j/n) if abs(f)<=22 else 0j))
            for j,row in enumerate(rows) for f in (-31,-23,-22,-1,0,12,22,23,31))
    assert err<1.e-10
    assert max(abs(sum(abs(x)**2 for x in row)-rho) for row in rows)<1.e-10
    assert abs(sum(rows[0]).real/rho-1)>.3   # Remove rho intentionally, must fail.
    print("circle kernel, sharp edges, covariance, dilation and missing-factor control PASS")

def hamiltonian():
    # Periodic pseudospectral quadrature, degree four products integrated exactly.
    # Measure independent drift components on a field with several unequal modes.
    n=101
    x=[complex(2,1),complex(-.6,1.3),complex(3.1,.8),complex(1.7,-.5)]
    freqs=[-5,-1,3,7]
    r1=r2=0
    for j in range(n):
        f=[z*c.exp(2j*pi*j*k/n) for z,k in zip(x,freqs)]
        U=sum(f)
        U2=-sum(k*k*z for k,z in zip(freqs,f))
        derivative=-U2+U*abs(U)**2
        r1+=2*(derivative.conjugate()*1j*(U2-U*abs(U)**2)).real/n
        r2+=2*(derivative.conjugate()*U2).real/n
    assert abs(r1)<1.e-9 and r2<0
    # Cartesian two-coordinate trace for a circular Brownian of unit variance.
    def V(x,y):return F(1,2)*(x*x+y*y)**2
    def delta(h):return (V(3+h,4)+V(3-h,4)+V(3,4+h)+V(3,4-h)-4*V(3,4))/(4*h*h)
    assert (4*delta(F(1,2))-delta(F(1)))/3==2*25
    print("skew drift, dissipative sign, two-component Ito factor PASS")

def independent_rate(q,p,v,target):
    # Separate quadrature. J0 from integral over y in [0,1] of exp(s*B*y*y).
    a=1/20
    B=m.hypot(1,a)*(1-q*q)/2
    def constants(N):
        J=sum(m.expm1(B*((j+.5)/N)**2)/(B*((j+.5)/N)**2) for j in range(N))/N
        H=sum(p*p+p*q*q/3+v*z/3+2*v*p*z+v*v*z*z for z in ((j+.5)/N for j in range(N)))/N
        power=sum(p+v*((i+.5)/N) for i in range(N))/N
        noise=m.sqrt(pi/4)*m.sqrt(2*v*(1+2*q)/3)
        e=noise+J*m.sqrt((1+q)/(1-q)*2*power*H)
        return q*(m.log(2*p)-1-2*m.log(e)-2*a*q*q/3)/m.log(2)
    d=constants(16384)
    assert abs(d-constants(8192))<1.e-7 and d>target
    print("integral cross-check above",target,"PASS")

if __name__=="__main__":
    assert __debug__
    explicit_cut_tests()
    hamiltonian()
    independent_rate(.55,.027,.001,1.30)
    independent_rate(.7,.008,.0001,2.4)

