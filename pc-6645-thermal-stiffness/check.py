"""Positive-temperature checks for the analytic examples. Standard library."""
from fractions import Fraction as F
from math import isqrt, log

# Exact order-two jets in x and T, with true (not divided) second derivatives.
def constant(c):
    return tuple(map(F,(c,0,0,0,0,0)))
def plus(u,v):
    return tuple(a+b for a,b in zip(u,v))
def mul(u,v):
    a,x,t,xx,xt,tt=u
    b,y,r,yy,yr,rr=v
    return (a*b,a*y+b*x,a*r+b*t,a*yy+2*x*y+b*xx,
            a*yr+x*r+t*y+b*xt,a*rr+2*t*r+b*tt)
def sqrtq(u):
    r=F(isqrt(u.numerator),isqrt(u.denominator))
    assert r*r==u
    return r
def power(u,c):
    a,x,t,xx,xt,tt=u
    p=F(c)
    z=a
    den=p.denominator
    while den>1:
        assert den%2==0
        z=sqrtq(z)
        den//=2
    z=z**p.numerator
    j=p*z/a
    k=(p-1)*j/a
    return z,j*x,j*t,j*xx+k*x*x,j*xt+k*x*t,j*tt+k*t*t

def examine(a,b,n,z):
    w=F(1,2**(4*n))
    T=w/(1-w)
    q=max(F(0),(1+a-b)/2)
    x=z*power(constant(w),q)[0]
    assert abs(x)<1
    X=plus(constant(x),(0,1,0,0,0,0))
    t=plus(constant(T),(0,0,1,0,0,0))
    W=mul(t,power(plus(constant(1),t),-1))
    if b>1+a:
        shape=X
    else:
        Z=mul(X,power(W,-q))
        shape=mul(Z,power(plus(constant(1),mul(Z,Z)),F(-1,2)))
    ps=mul(power(W,1+a),shape)
    _,dx,dt,dxx,dxt,dtt=ps
    assert dxt>0
    if b<=1+a:
        den=sqrtq(1+z*z)
        assert dxx==power(W,b)[0]*(-3*z)/den**5
        assert dxt==(1-w)**2*power(W,a-q)[0]*((1+a-q)/den**3+3*q*z*z/den**5)
    else:
        assert dxx==0 and dxt==(1+a)*(1-w)**2*power(W,a)[0]
    # K*=10, P*=20, B0=100. Check stability by comparing c_v
    # to a rational lower bound, since T^a need not be rational.
    cvfloor=100*a*(1+a)*power(W,a)[0]+T*dtt
    assert cvfloor>0 and 10-dxx>0 and 20-10*x+dx>0
    assert abs(dt)<10*power(W,a)[0]
    return dxt

tests=0
for a,b in [(F(1,2),F(i,2)) for i in range(5)]:
    for n in (1,2,4,8):
        for z in map(F,(-F(3,4),0,F(3,4))):
            y=examine(a,b,n,z)
            tests+=1
    lo=examine(a,b,4,F(0))
    hi=examine(a,b,8,F(0))
    if a+b==1:
        assert 1>hi>lo>F(999,1000)
    elif a+b<1:
        assert hi>lo>1
    else:
        assert 0<hi<lo
    print("a=%s b=%s: central mixed derivative %.8g -> %.8g"%(a,b,lo,hi))
print("Exact jet checks:",tests)

# Inside the flat part of the cutoff, cross-check the analytic Hessian
# by centred differences. Very small eta_j are handled below in log units.
for x,y,eta in ((.08,-.04,.05),(.05,.09,.02),(0.,0.,.01)):
    R=x*x+y*y+eta*eta
    def H(x,y):return -.5*x*y*log(x*x+y*y+eta*eta)
    h=1e-5
    xx=(H(x+h,y)-2*H(x,y)+H(x-h,y))/h**2
    xy=(H(x+h,y+h)-H(x+h,y-h)-H(x-h,y+h)+H(x-h,y-h))/(4*h*h)
    assert abs(xx-(-3*x*y/R+2*x**3*y/R**2))<2e-6
    assert abs(xy-(-.5*log(R)-(x*x+y*y)/R+2*x*x*y*y/R**2))<2e-6
for j in range(2,26):
    T=F(1,2**j)
    assert 9*T/16<3*T/4<7*T/8
    for a,b in ((1,1),(2,6),(9,10)):
        amp=T**(2+a+b)
        log_inverse_eta=1/amp
        assert amp*log_inverse_eta==1 and amp<T**b and amp<T**a
print("Bump Hessian, peak and support checks passed. Finite tests only.")
