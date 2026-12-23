"""Reproducible low-mode, localization, likelihood and cost checks, Python 3."""
import math as m
from itertools import product
from fractions import Fraction as F

def norm2(x):
    return sum(abs(a)**2 for a in x)

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))

def packet(p):
    k0=3*p+2
    M=k0+p
    d=k0-p
    n=(2*M+1)**3-1
    b=2*n
    C=m.sqrt(3*n)*M
    s=4/d**2  # nu=1
    T=lambda i:max(p+1-abs(i),0)
    r=range(-p,p+1)
    H0=sum(T(i)**2 for i in r)
    H1=sum(T(i)*T(i-1) for i in r)
    assert H0-H1==p+1
    coeff={}
    field={}
    for sign,i,j,k in product([-1,1],r,r,r):
        x=sign*k0+i
        key=x,j,k
        c=T(i)*T(j)*T(k)
        coeff[key]=c
        field[key]=(1j*j*c,-1j*x*c,0j)
        assert dot(field[key],key)==0 and abs(x)>abs(j)
    z2=sum(norm2(v) for v in field.values())
    assert all(field[tuple(-x for x in k)]==tuple(a.conjugate() for a in v)
               for k,v in field.items())
    chord=0
    for j in range(3):
        e=tuple(int(i==j) for i in range(3))
        chord+=2*(z2-sum(dot(tuple(u.conjugate() for u in v),field[sub(k,e)]).real
                         for k,v in field.items() if sub(k,e) in field))
    upper=m.pi/(2*d)*(m.hypot(M+1,p+1)*m.sqrt(6*(1-H1/H0))+m.sqrt(2))
    radius=m.pi/2*m.sqrt(chord/z2)
    assert 0<radius<=upper
    # Form the Fourier vector before choosing polarization.
    def vector(ell):
        q=norm2(ell)
        v=[0j]*3
        for k,u in field.items():
            j=sub(ell,k)
            if j not in field:
                continue
            g=norm2(k)+norm2(j)-q
            time=m.exp(-q*s)*(-m.expm1(-g*s))/g
            for i in range(3):
                v[i]-=1j*dot(ell,u)*field[j][i]*time/z2
        return [a-e*dot(ell,v)/q for a,e in zip(v,ell)]
    assert max(map(abs,vector((0,1,0))))<1.e-14
    ell=(1,1,0)
    out=vector(ell)
    m0=(out[0]-out[1]).imag
    cross=sum(c*coeff.get(sub(ell,k),0) for k,c in coeff.items())
    assert F(cross,sum(c*c for c in coeff.values()))==F(H1,H0)**2
    terms=[]
    for k,c in coeff.items():
        j=sub(ell,k)
        if j in coeff:
            weight=(k[1]-k[0])*(2-k[0]-k[1])
            assert weight>=(k0-2*p)*(k0-2*p-2)>0
            g=norm2(k)+norm2(j)-2
            terms.append(weight*c*coeff[j]/z2*(m.exp(-2*s)-m.exp(-(2+g)*s))/g)
    assert m.isclose(m0,m.fsum(terms),rel_tol=2.e-12)
    G=2*(M*M+2*p*p-1)
    lo=(k0-2*p)*(k0-2*p-2)/(M*M+p*p)*(H1/H0)**2*m.exp(-2*s)*(-m.expm1(-G*s))/G
    assert m0>=lo>0
    # Construct one strictly positive intensity inside the sufficient range.
    alpha=m.log1p(lo/(C*s))/(4*m.sqrt(b))
    theta=(alpha/(4*C*s))**2
    penalty=C*s*m.expm1(alpha*m.sqrt(b)/2-b*m.log1p(-alpha/m.sqrt(b))/2)
    assert 0<theta and 0<alpha<m.sqrt(b) and 0<penalty<lo/2
    print("p=%2d modes=%6d radius<=%.5f m0=%.9g m*=%.9g theta=%.4g penalty/m*=%.5f"%
          (p,len(field),radius,m0,lo,theta,penalty/lo))
for p in (2,3,5,8,12):
    packet(p)

# Direct quadrature against the Gaussian null for known and independently hidden signs.
def integral(f):
    return m.fsum(f(i/100)*m.exp(-.5*(i/100)**2) for i in range(-1100,1101))/(100*m.sqrt(2*m.pi))
for val in (.4,1,1.6):
    assert abs(integral(lambda z:(val*z)**2)-val**2)<1.e-12
    assert abs(integral(lambda z:(val**2*(z*z-1)/2)**2)-val**4/2)<1.e-12
    h=.01
    for hidden,r,info in [(False,1,val**2),(True,2,val**4/2)]:
        dens=lambda z:m.exp(-.5*(h*val)**2)*(m.cosh(h*val*z) if hidden else m.exp(h*val*z))
        est=4*integral(lambda z:(1-m.sqrt(dens(z)))**2)/h**(2*r)
        assert abs(est/info-1)<.0004
# Heat path cost in units of unit pulse and temperature.
for gamma,s in ((.1,1.),(1.,.45),(5.,.5)):
    N=20000
    value=m.fsum((gamma*m.exp(-gamma*(s-(i+.5)*s/N))/m.sinh(gamma*s))**2
                 for i in range(N))*s/N/(2*gamma)
    assert m.isclose(value,1/m.expm1(2*gamma*s),rel_tol=5.e-9)
print("Gaussian scores, Hellinger orders and heat joining cost: PASS")
