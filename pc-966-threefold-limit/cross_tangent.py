"""Alternative scalar enclosure. Uses convexity of the angular primitive,
exact exponential cell masses and a sine formula for the speed correction.
"""
from flint import arb as B, ctx
from fractions import Fraction
from functools import lru_cache

ctx.prec=128
n=192
pi=B.pi()
m=Fraction(22,5)
a=B(2)/3
zero=B(0)

def num(r):
    return B(r.numerator)/r.denominator

@lru_cache(512)
def weights(z):
    t=num(z)
    if z==0:
        return [B(1)/n]*n,B(1)/2
    p=a*t
    v=(-p/n).exp()
    mass=(1-v)/p
    return [mass*v**k for k in range(n)],(1-(1+p)*(-p).exp())/p**2

@lru_cache(512)
def angles(z,b,mid=False):
    if not b:
        return [zero]*(n+1)
    if num(z*b)>pi/2:
        return [pi/2]*(n+1)
    assert num(z*b)<pi/2
    w=[B(2*i+int(mid))/(2*n) for i in range(n+1)]
    if not z:
        return [pi/2-(u/(2*num(b))).atan() for u in w]
    angle=num(z*b)
    k=angle.cos()/angle.sin()
    return [pi/2-(k*(num(z)*u/2).tanh()).atan() for u in w]

def upper(x,X,b,Bmax):
    d=num(X*Bmax).min(pi/2)
    initial=-num(b)*(2*B(2).log()-d**2/9)
    h=angles(X,Bmax/2)
    g=angles(x,b,True)
    end=angles(X,Bmax)
    c=[zero]
    for value in g[:n]:
        c.append(c[-1]+value/n)
    w,_=weights(x)
    _,norm=weights(X)
    u=initial
    result=zero
    for j in range(1,n+1):
        u+=(h[j-1]+h[j])/n
        result+=w[j-1]*(u+end[n-j]-c[n-j]).max(zero)
    return result/(2*pi*norm)

def lower(x,X,b,Bmax):
    d=num(x*b)
    D=num(X*Bmax).min(pi/2)
    # pi times the Poisson excess is atan(sin(2d)/(exp(v)-cos(2d))).
    if D<pi/4:
        sin_hi=(2*D).sin()
    elif d>pi/4:
        sin_hi=(2*d).sin()
    else:
        sin_hi=B(1)
    cos_hi=(2*d).cos()
    sin_lo=(2*d).sin().min((2*D).sin()).max(zero)
    cos_lo=(2*D).cos()
    kn=num(X)/n
    kp=num(m-X)/n
    loss=pi/2*(a*kn).exp()
    gain=zero
    for i in range(1,n):
        loss+=(sin_hi/((i*kn).exp()-cos_hi)).atan()*((i+1)*a*kn).exp()
    if X<m:
        for i in range(1,n+1):
            gain+=(sin_lo/((i*kp).exp()-cos_lo)).atan()*(-a*i*kp).exp()
    return (d+(pi-d)*(-a*num(m-x)).exp()+a*(kp*gain-kn*loss)/2)/pi

def check():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    assert 3*pi/2 < 7*B(2).log()
    stack=[(Fraction(0),m,Fraction(0),Fraction(7),0)]
    passed=passed2=outside=0
    while stack:
        x,X,r,R,k=stack.pop()
        if num(x*r)>pi/2:
            outside+=1
            continue
        assert num(x*r)<pi/2
        v=upper(x,X,r,R)+B(1)/1000
        if v<B(1)/3:
            passed+=1
        elif v<lower(x,X,r,R):
            passed2+=1
        else:
            assert k<28,(x,X,r,R)
            if X-x>=4*(R-r):
                t=(X+x)/2
                stack.extend([(x,t,r,R,k+1),(t,X,r,R,k+1)])
            else:
                u=(R+r)/2
                stack.extend([(x,X,r,u,k+1),(x,X,u,R,k+1)])
    print("Alternative domains at margin 1/1000:",passed,passed2,outside)

if __name__=="__main__":
    check()
