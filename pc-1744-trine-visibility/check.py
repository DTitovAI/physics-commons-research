"""Rational enclosures and an independent grid diagnostic, Python 3."""
from fractions import Fraction as F
from math import isqrt, factorial, sqrt, cos, sin, pi

def enclose_sqrt(x):
    d=10**19
    n=isqrt((x.numerator*d*d)//x.denominator)
    return F(n,d),F(n+1,d)

def atan(x):
    assert 0<x<1
    u=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(34))
    return u,u+x**69/69

def cut(x):
    return enclose_sqrt((1+x)/(1-x))

def bounds():
    s0,s1=enclose_sqrt(F(3))
    a,b=atan(F(1,5))
    u,v=atan(F(1,239))
    p0,p1=16*a-4*v,16*b-4*u
    assert F(31415,10000)<p0<p1<F(22,7)
    h0=F('0.629960524947436582')
    h1=h0+F(1,10**18)
    assert 4*h0**3<1<4*h1**3
    k0=enclose_sqrt(1-h1*h1)[0]
    k1=enclose_sqrt(1-h0*h0)[1]
    g0,g1=1/(2*k1),1/(2*k0)
    assert 24*g1*g1<10 and 4*s0*g0*h0>F(8,3)
    alpha0=2*atan(h0/(1+k1))[0]
    alpha1=2*atan(h1/(1+k0))[1]
    assert alpha0>h1*k1
    S0=3*s0*(F(1,8)-(alpha1-h0*k0)/(2*p0))
    S1=3*s1*(F(1,8)-(alpha0-h1*k1)/(2*p1))
    assert F('0.49052302308830')<S0<S1<F('0.49052302308831')
    print('S strictly in (0.49052302308830, 0.49052302308831)')
    print('eta strictly in (0.98104604617660, 0.98104604617662)')
    print('gamma approx',format(float(g0),'.12f'))
    for off,lo,hi in [(0,'0.3545','0.3547'),(-1,'0.3404','0.3406'),(1,'0.3683','0.3685')]:
        assert F(lo)<cut(-k1+F(off,64))[0]<cut(-k0+F(off,64))[1]<F(hi)
    assert F(3545+3406,3545-3406)<54 and F(3683+3547,3683-3547)<54
    assert sum(F(4**i,factorial(i)) for i in range(15))>54
    assert F(90,64**2)/p0**2/15<F(1,6000)
    M,m=72,15
    nproj=M**2
    ntrine=2*m*m*(2*m//3)
    assert (nproj,ntrine,nproj+ntrine)==(5184,4500,9684)
    p=F(1,5000)
    pi2=F(22,7)**2
    q=(1-p)*(F(33,2)-32*pi2/(24*M**2)-pi2/(16*m**2))
    H=16+F('0.490524')+F(1,6000)
    gap=q-H
    assert gap>F(7,10000)
    r=F(1,200000)
    assert 2*r*(32+1+2*g1+H)<F(52,100000)<gap
    assert 4*r<=p/6 and r<F(1,48)
    print('settings',nproj,ntrine,'certified gap >',gap)
    print('perturbed unnormalized gap >',gap-104*r)
    return float(g0),float(S0)

def cells(g,S):
    # Midpoints on the sphere, no use of the analytic sector switch.
    nz,nt=320,720
    tab=[(cos(2*pi*(j+.5)/nt),sin(2*pi*(j+.5)/nt)) for j in range(nt)]
    counts=[0,0,0]
    s=q=0.0
    for i in range(nz):
        z=(2*i+1)/nz-1
        r=sqrt(1-z*z)
        for a,b in tab:
            proj=(r*a,r*(-a+sqrt(3)*b)/2,r*(-a-sqrt(3)*b)/2)
            win=max(range(3),key=lambda j:proj[j]-g*(2*proj[j]**2-r*r))
            counts[win]+=1
            x=proj[win]
            s+=x
            q+=2*x*x-r*r
    n=nt*nz
    assert len(set(counts))==1 and abs(q/n)<.004 and abs((s-g*q)/n-S)<.0002
    print('diagnostic grid counts',counts,'quadrupole',round(q/n,7),'score',round((s-g*q)/n,7))
if __name__=='__main__':
    cells(*bounds())
