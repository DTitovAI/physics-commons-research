"""Differentiate the cubic-law physical solution and its vacuum extension.
Standard library numerical cross-check with fixed tolerances."""
from itertools import product
from math import sqrt,pi
if not __debug__:
    raise ValueError("Enable assertions")
d=.625
w=-.22

def geo(t,tau):
    c=t/tau-1
    b=sqrt(1+c*c)
    R=d*tau*b
    Rdot=d*c/b
    h=d/tau/b**3
    D=d*(1+tau*sqrt(2)+t)-R
    return w*t,R,Rdot,h,D

def fields(t,x,tau):
    X,R,v,h,D=geo(t,tau)
    l=x-X
    y=(abs(l)-R)/D
    if y<=0:
        U=w+v/R*l
        B=h/(2*R)*(R*R-l*l)
    else:
        U=w+(1 if l>0 else -1)*(v+(d-v)*y)
        B=-h*D*y*(1-y)**2
    rho=sqrt(max(0.,2*B/3))
    return U,B,rho,rho*U,rho*U**2+rho**3

def test(t,x,tau,inside):
    h=tau*2**(-18)
    u,b,*_=fields(t,x,tau)
    def diff(a,b):
        return [(i-j)/(2*h) for i,j in zip(a,b)]
    ut,bt,rt,mt,_=diff(fields(t+h,x,tau),fields(t-h,x,tau))
    ux,bx,_,mx,fx=diff(fields(t,x+h,tau),fields(t,x-h,tau))
    assert abs(rt+mx)*tau<2e-7 and abs(mt+fx)*tau<2e-7
    X,R,v,a,D=geo(t,tau)
    if inside:
        assert abs(ut+u*ux+bx)*tau<2e-7
        assert abs(bt+u*bx+2*b*ux)*tau<2e-7
    else:
        y=(abs(x-X)-R)/D
        assert abs(ut+u*ux+bx-(1 if x>X else -1)*3*a*y*(1-y))*tau<2e-7
        assert abs(bt+u*bx-b*((d-v)/D-3*v/R))*tau<2e-7

n=0
for tau,z in product([1.,1/4,1/64,1/1024],[.05,.3,.8,1.,1.5,4.,10.]):
    t=tau*z
    X,R,v,a,D=geo(t,tau)
    for y,s in product([.02,.25,.5,.75,.98],[-1,1]):
        test(t,X+s*y*R,tau,True)
        test(t,X+s*(R+y*D),tau,False)
        n+=2
    # Integrate the density by midpoints. Exact mass is independent of time.
    M=d*d*tau*pi/(2*sqrt(3))
    N=4096
    approx=2*R/N*sum(fields(t,X+R*(-1+(2*i+1)/N),tau)[2] for i in range(N))
    assert abs(approx/M-1)<3e-6
print("Cubic gas and both moving collars,",n,"points, scaled derivative tolerance 2e-7")
print("Cubic mass conservation, 28 checks, relative tolerance 3e-6")
G=3*(sqrt(2)-1)/2
for k in range(1,43):
    t=.433*2**(-k)
    # One pulse at each scale. Compute maximal compressive slope.
    def neg(tau):
        X,R,v,a,D=geo(t,tau)
        return max(0.,-v/R)
    S=max(neg(2.**(-j)) for j in range(1,50))
    assert .15<t*S<=G/3+1e-12
print("42 scales with t times peak compression between 0.15 and beta")
