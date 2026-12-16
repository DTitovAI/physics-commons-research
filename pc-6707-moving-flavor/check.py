"""Exact kernel and coefficient tests, plus a direct streaming lattice test."""
from math import cos,sin,pi,exp,sqrt,cosh,sinh
from cmath import exp as ce
from fractions import Fraction as F

def triangle(w):
    return max(0,1-abs(w)/F(4))

def moment(n):
    # integral of two triangles by exact Simpson on each polynomial piece
    knots=sorted(set(map(F,[-4,0,4,n-4,n,n+4])))
    def f(x):
        return triangle(x)*triangle(n-x)
    return sum((r-l)*(f(l)+4*f((l+r)/2)+f(r))/6 for l,r in zip(knots,knots[1:]))

for n in range(5):
    assert moment(n)==F(8,3)-F(n*n,4)+F(n**3,32)
assert moment(8)==0
r1,r2=moment(1)/moment(0),moment(2)/moment(0)
assert (r1,r2)==(F(235,256),F(23,32))
u=F(3,37)
v=F(3,5)
rho=1-u*u
def W(eta):
    return (1-eta*v*v)**2+(1-v*v)**2/2
z=-u*W(-1)*(1+u*u-rho*r1)/4
h=rho/8*sum(W(s)*((1-s*u*u)*(r1-1)-rho*((1+r2)/2-r1)) for s in (-1,1))
assert z<0 and h<0
print("I1/I0 and I2/I0",r1,r2)
print("peak-age-zero quadratic coefficients / (epsilon I0^3)",z,h)

def pulse(t):
    b,g=.6,.51
    d=g+b*cosh(2*g*t)
    return 2*sqrt(b*g)*cosh(g*t)/d,2*sqrt(b*g)*sinh(g*t)/d,1-2*g/d
def kernel1(x,l):
    return (1+2*sum((1-n/(4*l))*cos(n*x/l) for n in range(1,4*l)))/(2*pi*l)
def direct(M,l,t,age):
    # Direct discrete sum using separability, with physically shifted sites.
    a=2*pi/M
    def sums(velocity):
        xs=[a*j+t*velocity for j in range(M*l)]
        k=[a*kernel1(x,l) for x in xs]
        return sum(k),sum(y*ce(-1j*x) for y,x in zip(k,xs))
    dirs=[(x,y,.6*s,s) for s in (-1,1)
          for x,y in ((.8,0),(0,.8),(-.8,0),(0,-.8))]
    p,q,uz=pulse(t-age)
    assert abs(p*p+q*q+uz*uz-1)<1e-12
    for x,y,vz,s in dirs:
        f=0j
        d=0.
        for X,Y,V,S in dirs:
            c=(1-x*X-y*Y-vz*V)/8
            kx=sums(X-x)[0]
            ky=sums(Y-y)[0]
            k0,k1=sums(V-vz)
            d+=c*kx*ky*k0*S*uz
            f+=c*kx*ky*k1*(p+1j*S*q)
        w=p+1j*s*q
        wt=1j*((d+vz)*w-s*uz*f)
        ut=(f.conjugate()*w).imag
        j=1e-5
        pp,qq,uu=pulse(t-age+j)
        pm,qm,um=pulse(t-age-j)
        assert abs(wt-((pp-pm)+1j*s*(qq-qm))/(2*j))<2e-9
        assert abs(ut-s*(uu-um)/(2*j))<2e-9
for M in [10,11,16]:
    for l in [1,2,3]:
        for t in [0.,.7,4.,5.,7.25]:
            direct(M,l,t,5.)
assert abs(pulse(0)[2]-3/37)<1e-14
print("360 direction/time/box/spacing tests of the moving mean field passed, turnover 3/37")

# A wrong resolution that aliases the Fourier side bands must fail.
def sideband(M,x):
    return sum(2*pi/M*kernel1(2*pi*j/M+x,1)*ce(-1j*(2*pi*j/M+x)) for j in range(M))
assert abs(sideband(4,0)-.75)>.1 and abs(sideband(4,0)-sideband(4,.4))>.1
print("underresolved control rejected")

# Verify the signed cancellation in (12) including mixed flavor bins.
# Velocities are 4 cardinal directions plus the polar axis.
V=[(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1)]
weights=[F(k,15) for k in (1,4,5,2,3)]
vals=[F(7,10),F(1,4),F(1,2),F(4,5),F(3,10)]
offsets=[(F(3,5),F(4,5)),(F(5,13),F(-12,13))]
u=F(5,13)
ca,sa=F(4,5),F(3,5)
def signs(i):
    return ((1,vals[i]),(-1,1-vals[i]))
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
raw=split=allbins=internal=0
for i,vi in enumerate(V):
    for j,vj in enumerate(V):
        d=weights[i]*weights[j]*(1-dot(vi,vj))**2
        for co,si in offsets:
            for refl in [-1,1]:
                if vals[i]>F(1,2)>=vals[j]:
                    split-=d*u*(1+u*u-(1-u*u)*co*ca)*(vals[i]-vals[j])/2
                for s,wi in signs(i):
                    for t,wj in signs(j):
                        angle=co if s==t else ca*co+refl*s*sa*si
                        value=d*wi*wj*(1-s*t*u*u-(1-u*u)*angle)*(t-s)*u/4
                        allbins+=value
                        if vals[i]>F(1,2):
                            raw+=value
                            if vals[j]>F(1,2):internal+=value
assert internal==allbins==0 and split==raw<0
print("five directions, mixed signs: global and internal sums 0, crossing term",raw)
