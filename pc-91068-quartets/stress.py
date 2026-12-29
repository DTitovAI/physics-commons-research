"""Algebra and interval controls. Run with python3 -IB stress.py."""
from fractions import Fraction as F
import runpy
from pathlib import Path
import random
import math
c0=runpy.run_path(str(Path(__file__).with_name("check.py")))
I,S,frac=[c0[k] for k in ('I','S','frac')]
def box(x):return frac(x.numerator,x.denominator)
def includes(x,r):return x.l<=S*r<=x.u
rng=random.Random(12049)
for _ in range(1500):
    a,b=[F(rng.randrange(-300,301),rng.randrange(1,400)) for _ in range(2)]
    x,y=box(a),box(b)
    assert includes(x+y,a+b) and includes(x-y,a-b)
    assert includes(x*y,a*b) and includes(x.sq(),a*a)
    assert includes(x.sq().nonnegroot(),abs(a))
    if b:assert includes(x/y,a/b)
print('1500 signed rational interval controls passed')
p=[F(23 if k%2==0 else 0,4*(k+1))-F(2+(-1)**k,4) for k in range(1,5)]
coef=[F(1)]
for k in range(1,5):
    coef.append(-sum(coef[k-j]*p[j-1] for j in range(1,k+1))/k)
assert [x*92160 for x in coef]==[92160,23040,-50880,-5520,6719]
def poly(x):
    z=0
    for r in coef+[0]:z=z*x+r
    return 92160*z
cp=c0['cp']
for j in range(5):
    for i in range(65):
        x=F((64-i)*cp[j].u+i*cp[j+1].l,64*S)
        lev=box(poly(x))
        y=[c0['inverse'](j,w) for w in [lev.l,lev.u]]
        assert min(s[0] for s in y)<=x*S<=max(s[1] for s in y)
print('Newton coefficients and 325 monotone branch controls passed')
# Direct Cartesian construction, independent of the interval evaluation.
# Angles alpha (polar angle), phi (site azimuth), beta (arm rotation).
co,si=math.cos,math.sin
def rot(x):return complex(co(x),si(x))
def mix(a,x,b,y):return [a*u+b*v for u,v in zip(x,y)]
def entry(a,b,left,right):
    dot=lambda x,y:sum(u*v for u,v in zip(x,y))
    return dot(left,a)*dot(right,a)-dot(left,b)*dot(right,b)
def close(x,y):
    assert abs(x-y)<4e-12*(1+abs(x)+abs(y)),(x,y)
for _ in range(750):
    alpha,phi,beta=rng.uniform(.1,3.04),rng.uniform(-4,4),rng.uniform(-4,4)
    t,r=co(alpha),si(alpha)
    X=[t*co(phi),t*si(phi),-r]
    Y=[-si(phi),co(phi),0]
    a=mix(co(beta),X,si(beta),Y);b=mix(-si(beta),X,co(beta),Y)
    ap=mix(2**-.5,a,2**-.5,b);bp=mix(-2**-.5,a,2**-.5,b)
    W=[1,1j,0];Z=[0,0,1]
    D=lambda x,y:entry(a,b,x,y)
    E=lambda x,y:entry(ap,bp,x,y)
    w=rot(2*beta);u=rot(phi)
    close(D(Z,Z),r*r*w.real)
    close(E(Z,Z),-r*r*w.imag)
    close(-D(W,Z)+1j*E(W,Z),u*r*(t+1)*w)
    close(-D(W,Z)-1j*E(W,Z),u*r*(t-1)*w.conjugate())
    close(-2*(2*t*D(W,Z)+r*u*D(Z,Z)),
          u*r*((3*t-1)*(t+1)*w+(3*t+1)*(t-1)*w.conjugate()))
    P=(D(W,W)-1j*E(W,W))/4
    Q=(D(W,W)+1j*E(W,W))/4
    R=((t*D(W,W)+2*r*u*D(W,Z))/2-P+Q)/3
    h=r**4
    val=h*w*w
    L=[h,-(1+t)**2/(1-t)*val+(1+t)*h,
       (1-t)**2/(1+t)*val.conjugate()+(t-1)*h,
       2*(1+t*t)*val.real+4j*t*val.imag-2*r*r*h]
    for x,y in zip(L,[P*Q,P*R,Q*R,R*R]):close(u**4*x,16*y)
print('750 Cartesian frame and fourth-mode controls passed')
