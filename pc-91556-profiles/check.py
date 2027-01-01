"""Finite diagnostics only. Python standard library."""
from fractions import Fraction as Q
from math import pi,cos,sin,comb,sqrt,asin,acos,log,atan,sinh,ceil
from cmath import exp
# Check the minimum of X on squared-amplitude grids and the two selection cases.
def cost(p,q):
    return (p+q-Q(1,2))**2+2*p*q
for i in range(129):
    p=Q(i,128)
    q0=max(0,Q(1,2)-2*p)
    v=p-3*p*p if 4*p<=1 else (p-Q(1,2))**2
    assert cost(p,q0)==v
    for j in range(129):
        q=Q(j,128)
        assert cost(p,q)>=v
        if 1<=16*p<=4:assert v>=Q(13,256)
        if 16*p<=1 and 16*q<=1:assert cost(p,q)>=p+q
print("rational X grid:",129**2,"pairs")

# Remez: solving cosh(2D acosh(sec(s/4))) = cosh(gamma H)
# gives the exact model length. Choose log-safe values (D/R below).
for gamma in (0.25,0.5,1.0):
    ratios=[]
    for h in (100,300,900,2700):
        # idealized degree D/R=1+1/H with no integer rounding
        # only the linear factor is evaluated for very large h
        ratio=2*gamma/(1+1/h)
        if h<600:
            from math import exp as rexp
            lam=h*rexp(-h)
            x=gamma*lam/(2*(1+1/h))
            assert abs(4*atan(sinh(x))/lam-ratio)<2e-14
        ratios.append(ratio)
    print("predicted local length / lambda, exponent",gamma,":",
          " ".join("%.6f"%x for x in ratios))

# Normalize an admissible asymmetric family obtained by integrating
# cos(k/2)^(2R)/mean - 1. This is a test family, not a minimizing assumption.
def model(R):
    c=comb(2*R,R)/4**R
    a=2*acos(c**(1/(2*R)))
    b=[2*comb(2*R,R+j)/(pi*j*comb(2*R,R)) for j in range(1,R+1)]
    peak=velocity(b,a)
    return a,[x/peak for x in b]
def velocity(b,x):
    return sum(u*sin(j*x) for j,u in enumerate(b,1))
def energy(b,x):
    return -sum(u*cos(j*x)/j for j,u in enumerate(b,1))
def reflected(b):
    return [u*(-1)**(j+1) for j,u in enumerate(b,1)]
def dft(b,N):
    t=len(b)**2
    row=[exp(-1j*t*energy(b,2*pi*j/N)) for j in range(N)]
    def rec(z):
        if len(z)==1:return z
        a,d=rec(z[::2]),rec(z[1::2])
        r=[e*exp(2j*pi*j/len(z)) for j,e in enumerate(d)]
        return [x+y for x,y in zip(a,r)]+[x-y for x,y in zip(a,r)]
    return [v/N for v in rec(row)]
def inverse(b,y,L,U,inc):
    for i in range(53):
        x=(L+U)/2
        if (velocity(b,x)<y)==inc:L=x
        else:U=x
    return (L+U)/2
for R in (3,6,12,24):
    a,b=model(R)
    rb=reflected(b)
    assert abs(velocity(b,a)-1)<1e-12
    assert abs(velocity(rb,pi-a)-1)<1e-12
    length_errors=[]
    for i in range(1,100):
        y=i/100
        p=inverse(b,y,0,a,True)
        q=inverse(b,y,a,pi,False)
        assert abs(velocity(b,p)-y)<1e-11 and abs(velocity(b,q)-y)<1e-11
        length_errors.append(abs(q-p-pi*(1-y)))
        assert abs(velocity(b,q)-(1-q/pi))<=(a+length_errors[-1])/pi+1e-12
    u=dft(b,4096)
    z=dft(rb,4096)
    assert abs(sum(abs(x)**2 for x in u)-1)<1e-11
    err=max(abs(y-(-1)**j*x.conjugate()) for j,(x,y) in enumerate(zip(u,z)))
    assert err<2e-11
    value=lambda row:R**2*sum(abs(x)**4 for x in row)
    I=value(u)
    assert abs(I-value(dft(b,8192)))<2e-10
    print("R=%2d a=%.6f I=%.7f reflection error < 2e-11, max inverse discrepancy %.6f"%
          (R,a,I,max(length_errors)))
print("Finite tests passed. No asymptotic inference from samples.")
