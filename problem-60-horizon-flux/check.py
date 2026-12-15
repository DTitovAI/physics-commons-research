"""Rational regression checks of the static level identities. No symbolic packages."""
from fractions import Fraction as F

def model(h,r):
    # Areas in units of 4 pi. r is the model areal radius.
    m=(h+h**3)/2
    k=h+m/h**2
    assert 2*k*h==1+3*h*h
    assert (1/h**2+3)**2*h*h/(4*k*k)==1
    v2=1+r*r-2*m/r
    assert v2>0
    w=r+m/r**2
    dw=1-2*m/r**3
    Y=-r*r*dw
    assert Y==1-v2
    assert (1-Y)/v2==1
    # dY/dv = -2v, also from -v dY/dv = integral H^2 / 2.
    assert (-2*r*dw-r*r*6*m/r**4)/w==-2
    assert -2*w/r+3==dw

def soliton(r,y):
    # Local models, not spherical exteriors.
    f=r*r-1/r
    fp=2*r+1/r**2
    fpp=2-2/r**3
    assert fpp==2*f/r**2
    assert fp+f/r==3*r
    # V=r. Divide all spatial integrals by the period product and sqrt(f).
    # Here we test the derivative of -Y/v^2, removing 4 pi/v^2.
    Y=-fp/2
    Yprime=-fpp/2-fp**2/(4*f)
    S=r*(fp/2-f/r)**2/(2*f)
    H2=r*(fp/2+f/r)**2/f
    assert Y==-H2/4+S/2
    assert -r*Yprime==H2/2+S
    assert 2*Y-r*Yprime==2*S and S>0
    # V=ry. Check static equations via the three sectional curvatures
    # of ds^2+f dtheta^2 + r^2 dy^2, dr/ds=sqrt(f).
    A=fp*y/2
    B=f*y/r
    assert A==r*y*(3-fpp/2-fp/(2*r))
    assert B==r*y*(3-fp/r)
    assert 2*A+B==3*r*y
    # Compute the scaled divergence (V/w) div(grad(w)/V) by differentiating w.
    W=1+f*y*y
    wr=fp*y*y/(2*W) # partial_r w / w
    wy=f*y/W
    wrr=fpp*y*y/(2*W)-wr*wr
    wyy=f/W-wy*wy
    direct=f*wrr+(fp+f/r)*wr+wyy/r**2-(f*y*wr+wy/r)/(r*y)
    # Project the Hessian diag(A,A,B) onto the level and its normal.
    T=(A+B*f*y*y)/W
    h2=(A*A+T*T)/W
    mixed2=f*y*y*(A-B)**2/W**2
    G=mixed2/W
    assert G>0 and direct==h2+G and direct!=h2
    return G

if __name__=='__main__':
    if not __debug__: raise SystemExit("enable assertions")
    radii=[F(1,100),F(1,3),F(1,2),F(3,5),F(1),F(100)]
    offsets=[F(1,10**n) for n in range(0,13)]+[F(25),F(1000)]
    for h in radii:
        for s in offsets:model(h,h+s)
    print("Kottler horizon, lapse and flux checks:",len(radii)*len(offsets))
    samples=[soliton(1+s,y) for s in offsets for y in radii]
    print("Local shear and mixed-gradient checks:",len(samples))
    print("Omitting the mixed term fails in",sum(g>0 for g in samples),"tests")
    print("Mixed term at r=2, y=1:",soliton(F(2),F(1)))
