"""Independent finite checks for critical-window.md and two-waves.md."""
from fractions import Fraction as F
from math import factorial
from decimal import Decimal as D, getcontext
if not __debug__: raise SystemExit("Enable assertions")
getcontext().prec=75
# Rigorous rational enclosure for optimum with two equal-energy waves.
def alternate(n):
    return sum((F((-1)**i,factorial(i)) for i in range(n+1)),F())
lower,upper=alternate(41),alternate(40)
assert 0<lower<upper<1
def box(x):
    a,b=lower**x,upper**x
    p=a*a*(1-b)**2,b*b*(1-a)**2
    f=lambda t:(1-(1+2*x+2*x*x)*t*t)/(2*x*x)
    return p,(f(b),f(a))
a,b=box(9),box(16)
def bounds(q):
    l,r=q
    assert 0<r-l<F(1,10**40)
    return ((10**18*l)//1,-((-10**18*r)//1))
assert a[0][0]>b[0][1] and a[1][0]>b[1][1]
for i,name in enumerate(("eta squared","max V/M^2")):
    print(name,bounds(tuple((a[i][u]+b[i][u])/2 for u in (0,1))),"times 10^-18")
assert F(63,400)*F(50**4,8**5)*F(4,9)**2>4
assert F(9,20)*F(50**4,8**3)>4000

def pv(x):
    z=(-x).exp()
    return z*z*(1-z)**2,(1-(1+2*x+2*x*x)*z*z)/(2*x*x)
def phi(x):
    return (1-(-x).exp())/x
def triangle(x,c):
    # Triangle integral of the Gaussian correlation at two times.
    r=1/c
    if r==1:
        m=(-x).exp()
        t=(1-(1+2*x)*(-2*x).exp())/(2*x*x)
    else:
        m=((-r*x).exp()-(-x).exp())/((1-r)*x)
        t=2*(phi((1+r)*x)-phi(2*x))/((1-r)*x)
    return m,t-m*m
for c in (D(1)/4,D(1)/2,D(1),D(2),D(5)):
    for x in (D('1e-10'),D('.03'),D(1),D(8),D(30),D(200),D(1000)):
        m,v=triangle(x,c)
        assert 0<v<=2*x/(3*c) and v*x*x<=c/(1+c)+D('1e-70')
        if x<D('1e-9'): assert abs(v/x-2/(3*c))<D('1e-7')
        if x>=1000: assert abs(x*x*v-c/(1+c))<D('1e-65')
        if c==1: assert abs(v-pv(x)[1])<D('1e-52')
    print("Sc",c,"tested small and large frequency constants")
tested=0
for h in (D(1),D('0.5'),D('0.01')):
    # One-dimensional lattice and nearest support lines.
    radii=[h*(k*k) for k in range(1,201)]
    values=[pv(x) for x in radii]
    for k,x0 in enumerate(radii[:-1]):
        x1=radii[k+1]
        if x0<8 or x1>9*x0/4 or x1>120: continue
        (p0,v0),(p1,v1)=values[k:k+2]
        ell=(v0-v1)/(p0-p1)
        b=v1-ell*p1
        assert ell>4000 and b*ell>4
        assert all(v<=b+ell*p+D("1e-65") for p,v in values)
        tested+=1
print("tested",tested,"support lines against 200 radii per lattice")
