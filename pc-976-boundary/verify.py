"""Exact 1D check, independent of the matrix multiplier algebra in spinors.md.
Polynomials are coefficients in ascending powers of cos(theta). No dependencies.
"""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext

def add(*ps):
    return tuple(sum((p[i] for p in ps if i<len(p)), F(0))
                 for i in range(max(map(len, ps))))

def scale(s,p):
    return tuple(s*a for a in p)

def mul(a,b):
    z=[F(0)]*(len(a)+len(b)-1)
    for i,s in enumerate(a):
        for j,t in enumerate(b):
            z[i+j]+=s*t
    return tuple(z)

def mean(p):
    return sum((x/(j+1) for j,x in enumerate(p) if not j%2), F(0))

def flip(p):
    return tuple(a*(-1)**i for i,a in enumerate(p))

unit=(F(1),)
jplus=(F(1),F(1))
Y=(F(-1,2),F(0),F(3,2))
def dirac(u):
    return add(u,mul(jplus,tuple(i*u[i] for i in range(1,len(u)))))
def det(a,b):
    # Coefficient of t*s / 2, for u(x)=t*a(x)+s*b(x), reflected partner u(-x).
    d=mul(jplus,add(mul(a,flip(dirac(b))),mul(b,flip(dirac(a)))))
    return scale(F(1,4),add(d,flip(d)))
def N(a,b,z=unit):
    return mean(mul(mul(a,b),mul(z,jplus)))
def B(a,b,z=unit):
    return mean(mul(z,det(a,b)))
C,L=F(3,4),F(1,8)
def E0(a,b):
    return (N(flip(dirac(a)),flip(dirac(b)))-C*N(a,b))/2
def F0(a,b):
    return E0(a,b)-L*B(a,b)
def spec0(a,b):
    return E0(a,b)-L*N(a,b)
def perturb(a,b):
    return -N(a,b,Y)/2

# Solve the scalar degree-2 stationarity equations without P and S.
# Both basis vectors have zero mean in the spin-up column normalization.
a,b=(F(-1,3),F(1)),(F(-1,3),F(0),F(1))
assert N(a,unit)==N(b,unit)==0
assert B(unit,unit)==N(unit,unit)==1 and E0(unit,unit)==L
def solve2(mat, rhs):
    x,y=mat[0]
    z,t=mat[1]
    return (t*rhs[0]-y*rhs[1])/(x*t-y*z), (x*rhs[1]-z*rhs[0])/(x*t-y*z)
i,j=solve2([[spec0(r,s) for s in (a,b)] for r in (a,b)],
           [-perturb(unit,r) for r in (a,b)])
q=add(scale(i,a),scale(j,b))
# det'(1) p = 0 selects the admissible tangent, then optimize on that line.
v=add(scale(B(unit,b,Y),a),scale(-B(unit,a,Y),b))
assert not any(det(unit,v)) and F0(v,v)>0
p=scale(-perturb(unit,v)/F0(v,v),v)
h=(F0(p,a)+perturb(unit,a))/B(unit,a,Y)
bs,bw=spec0(q,q),F0(p,p)
for k in range(19):
    z=(F(0),)*k+unit
    assert spec0(q,z)+perturb(unit,z)==0
    assert F0(p,z)+perturb(unit,z)-h*B(unit,z,Y)==0
assert (h,bs,bw,bs-bw)==(F(-2,13),F(1,48),F(1,65),F(17,3120))
assert any(det(unit,q))
# Normalize W pointwise up to O(eta^3), compute ordinary energy.
r=scale(F(-1,2),det(p,p))
assert not any(add(det(p,p),scale(2,det(unit,r))))
assert E0(p,p)+2*E0(unit,r)+2*perturb(p,unit)==-bw
assert spec0(q,q)+2*perturb(q,unit)==-bs
print("q, p in the spin-up chart:", *(tuple(map(str,x)) for x in (q,p)))
print("h =",h, "spectral =",bs,"determinant =",bw,"gap =",bs-bw)
print("Stationarity tested on degrees 0..18. Pointwise determinant normalized to order 2.")
# Local boundary geometry versus spectral normalization. Set R=1.
def localtest(r,kappa):
    length=2/r
    assert r*length/2==1 and kappa/(2*r)==F(1,4)
    eig=(1/(4*r*r)-F(1,16))/2
    return (eig/length)/((1-kappa)/4)
slots=localtest(F(1),F(1,2)),localtest(F(1,2),F(1,4))
assert slots==(F(3,8),F(5,8))
print("Required norm multipliers:",*slots)

# Directed rational brackets for the original two weight choices and matching
# boundary data of the vacuum torus. For z=m>0, z solves z^2+2Pz=1/4-xy.
def root_bounds(f,n):
    lo,hi=F(0),F(1)
    while hi**n < f:
        hi *= 2
    for _ in range(147):
        mid=(hi+lo)/2
        if mid**n<f:
            lo=mid
        else:
            hi=mid
    return lo,hi
x,y=F(3,8),F(1,8)
p=x*y
w=(1-p)**2/(1+(1-p)**2+(x*x+y*y)/8)
assert w==F(3721,7897)
def check_m(u,lo,hi):
    R4=(y*y/2+u/32)/(x*x/2+u/32)
    # Sphere-cap x circle and Einstein-Rosen data differ by boost 1/sqrt(3).
    da,db=F(-1,6)+F(1,3),F(-1,6)-F(1,3)
    assert (2*x/3*(1-da),2*x/3*da)==(F(5,24),F(1,24))
    assert (2*y*(1-db),2*y*db)==(F(3,8),-F(1,8))
    # In the balanced frame |X0|^2=1/24, |Y0|^2=3/8.
    b1,b2=2*p*(1-2*da)**2,2*p*(1-2*db)**2
    assert (b1,b2)==(F(1,24),F(3,8))
    assert 9*R4==(2*p+u*b2)/(2*p+u*b1)
    tl,th=root_bounds(R4,4)
    assert lo*(lo+x*th+y/tl)<F(1,4)-p<hi*(hi+x*tl+y/th)
    print("u =",str(u),":",float(lo),"< m <",float(hi))
check_m(w,F("0.280604604490"),F("0.280604604491"))
check_m(w/2,F("0.282273696020"),F("0.282273696021"))
check_m(F(0),F("0.283493649053"),F("0.283493649054"))

# Illustrative decimal checks for the zero-flux example.
def cyl_value(kappa,p,mult):
    w=(1-p)**2/(1+(1-p)**2+8*p*p)
    t=(1+4*w*mult).sqrt().sqrt()
    co,sh=(t+1/t)/2,(t-1/t)/2
    direct=((1+(kappa*sh)**2).sqrt()-kappa*co)/4
    # Solve the Fourier block equation for b, check response to the boost.
    assert abs(16*direct**2+8*kappa*co*direct+kappa*kappa-1)<D('1e-52')
    return direct
with localcontext() as ctx:
    ctx.prec=65
    k=(-D(1)/8).exp()
    for mult in (D(1),D('0.5'),D(0)):
        vals=[cyl_value(k,p,mult) for p in (D('0.25'),D('0.5'),D(1))]
        if mult:
            assert vals[0]<vals[1]<vals[2]
        else:
            assert vals[0]==vals[1]==vals[2]
        assert abs(vals[2]-2*vals[2]**2-(1-k*k)/8)<D('1e-52')
        print("Zero flux, weight factor",mult,"densities:",*[f"{v:.14f}" for v in vals])
# Stress the boost-balance formula in frames with very unequal traces.
# All values rational. r=1, kappa=1/2, a nonzero flux is allowed.
count=0
for lp in map(F,("1/16","1","5/2","8","320")):
    for boost in map(F,("1/1000","1/3","1","11","5000")):
        for ap in (F(-7), F(0), F(1,2), F(3,2)):
            for am in (F(-3), F(1,4), F(1,2), F(3,2)):
                k=F(1,2)
                p=lp*k*k/8
                sp,sm=2*p*(1-2*ap)**2,2*p*(1-2*am)**2
                xx,yy=p*boost**2,p/boost**2
                vp,vm=sp*boost**2,sm/boost**2
                u=(1-p)**2/(1+(1-p)**2+yy*vp+xx*vm)
                assert u==(1-p)**2/(1+(1-p)**2+p*(sp+sm))
                power=boost**4*(2*yy+u*vm)/(2*xx+u*vp)
                assert power==(2*p+u*sm)/(2*p+u*sp)
                assert (power==1)==(u==0 or sm==sp)
                assert boost**4*yy/xx==1
                count+=1
print("Exact boost and equality checks:",count)
