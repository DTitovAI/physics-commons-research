"""Independent formula checks. Not a PDE, compactness or formal proof checker."""
from fractions import Fraction as Q
from math import exp, sqrt, pi, fsum, e, sin, cos
from itertools import product

# Test Phi(z)=sqrt(eps) f(x,psi/sqrt(eps)) against independent polynomial jets.
# psi_x=-w, psi_y=u. The Laplacian of psi is minus the curl.
class Jet:
    def __init__(self,p,dx=0,dy=0,lap=0):
        self.p=p; self.x=dx; self.y=dy; self.l=lap
    def __add__(a,b):
        if not isinstance(b,Jet): b=Jet(b)
        return Jet(a.p+b.p,a.x+b.x,a.y+b.y,a.l+b.l)
    __radd__=__add__
    def __mul__(a,b):
        if not isinstance(b,Jet): b=Jet(b)
        return Jet(a.p*b.p,a.x*b.p+a.p*b.x,a.y*b.p+a.p*b.y,
                   a.l*b.p+a.p*b.l+2*(a.x*b.x+a.y*b.y))
    __rmul__=__mul__
def f(x,y):return x*x*y + 2*x*y*y + y*y*y + x
def fx(x,y):return 2*x*y+2*y*y+1
def fy(x,y):return x*x+4*x*y+3*y*y
n=0
for x,y,u,w,om,h in product(range(-2,3),range(-2,3),(1,3),(-3,1,6),(-2,4),[Q(1,5),Q(1,16),Q(1,512)]):
    X=Jet(x,1,0); Y=Jet(y,-w/h,u/h,-om/h)
    phi=f(X,Y)*h
    assert phi.x*u+phi.y*w==h*u*fx(x,y)
    assert phi.l==h*2*y-2*w*(2*x+4*y)+(u*u+w*w)/h*(4*x+6*y)-om*fy(x,y)
    n+=1
print("Independent exact test jets including transverse drift and wall-source sign:",n)

# Heat kernel derivative, peak, L2 integral on one side and the first moment
# by numerical integration compared with Fourier/analytic constants.
def gy(y,t):
    return -y*exp(-y*y/(4*t))/(2*t*sqrt(4*pi*t))
for t in (0.015625,.125,1.,2.,14.):
    n=24000; dy=12*sqrt(t)/n
    xs=[(j+.5)*dy for j in range(n)]
    pv=max(-gy(z,t) for z in xs)
    norm=dy*fsum(gy(z,t)**2 for z in xs)
    moment=2*dy*fsum(z*gy(z,t) for z in xs)
    assert abs(pv*t*sqrt(8*pi*e)-1)<1e-7
    assert abs(norm*16*sqrt(2*pi)*t**1.5-1)<1e-12
    assert abs(moment+1)<1e-12
    print("T %.6g    T peak %.10f    T^1.5 half L2^2 %.10f    first moment %.10f"%(t,t*pv,t**1.5*norm,moment))

# Time variable T(x)=x+x^2/4. Independently test the weak sign and varying A
# against the exact Fourier transform on a transverse sine at terminal cutoff x=2.
for xi in (.3,1.,2.,6.):
    n=40000; dx=2/n
    def integrand(x):
        # f(x,Y)=(1-x/2)^2 sin(xi Y).
        amp=(1-x/2)**2; ax=-(1-x/2); T=x+x*x/4; A=1+x/2
        return -xi*exp(-T*xi*xi)*(ax-A*xi*xi*amp)
    q=dx*fsum(integrand((j+.5)*dx) for j in range(n))
    assert abs(q/xi-1)<3e-7
    print("weak source check xi=%g relative error %.3g"%(xi,abs(q/xi-1)))

# Kernel geometry and power comparisons with equality guard.
n=0
for h,y,z in product(range(1,25),range(1,25),range(0,25)):
    assert Q(y,(h+z)**2+y*y)<=Q(1,2*h)
    n+=1
print("pointwise kernel checks:",n)
c=sqrt(8*pi*e)
assert 4*pi>c
print("flow coefficient %.10f, independent energy coefficient %.10f, ratio %.10f"%(c,4*pi,4*pi/c))
print("Checks cover formulas and constants, not the analytic limiting arguments.")
