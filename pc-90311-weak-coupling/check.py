"""Exact algebra and rational disk tests. No lens solver or network required."""
import sympy as sp
from sympy import Rational as F, I, symbols

def check_ring():
    w, A, C, d, m = symbols("w A C d m")
    B=d*C
    t=(C-A)/(B-A)
    n=(B-A)**2-m/t
    p=d*n*t**2
    f=lambda s:n/(s-A)+m/(s-B)
    g=lambda s:m/(s-A)+p/(s-C)
    z=A+n/(w-A)
    y=A-m/(w-B)
    v=A-m/(z-B)
    for q in [z-y-f(w),w-v-f(z),d*y-z-g(v),d*v-w-g(y),(z-A)*(w-A)-n]:
        assert sp.factor(q)==0
    assert sp.cancel(A-m/(A+n/(B-A)-B)-C)==0
    case={A:1,C:2,d:2,m:1}
    assert (B.subs(case),n.subs(case),p.subs(case))==(4,6,F(4,3))
    print("Ring parametrization, including one shared pole: four rows and circle verified")

def check_real(M,m,r,b):
    assert r*r+2*b*b<F(1,25)**2
    for target in [F(-1,25),F(1,25)]:
        def p(x):
            return x**4-target*x**3-(1+2*M+m)*x*x+target*x+m
        signs=[]
        for a0,a1 in [(-150,-145),(-4,-1),(1,4),(145,150)]:
            assert p(F(a0,100))*p(F(a1,100))<0
            signs.append(int(sp.sign(p(F(a0,100)))))
        assert signs==[1,-1,1,-1]
    assert M/F(1,2)**2>1 and 2*M/F(104,100)**2>1
    print("Four repelling real roots on disjoint intervals for every |target| <= 1/25")

def norm1(z):
    return abs(sp.re(z))+abs(sp.im(z))

def norm2(z):
    return sp.re(z)**2+sp.im(z)**2

def check_complex(M,m,r):
    # These are rational centers. The inequalities below are exact.
    centers=[I*F(x,10**12) for x in
        [533633144444,-302920051565,-158300432039,-39079327507]]
    for x,y in [(1482839299793,-19995962789),(16179491182,-13886977098)]:
        centers.extend([F(sign*x,10**12)+I*F(y,10**12) for sign in [-1,1]])
    R=F(1,10**8)
    poles=[(-1,M),(0,m),(1,M)]
    for i,z in enumerate(centers):
        assert all(norm2(z-t)>(2*R)**2 for t in centers[:i])
        res=z-I*r
        B,H=0,0
        for a,mass in poles:
            h=sp.conjugate(z)-a
            dist=max(abs(sp.re(h)),abs(sp.im(h)))-R
            assert dist>0
            res-=mass/h
            B+=mass/h**2
            H+=2*mass/dist**3
        B,res=sp.expand_complex(B),sp.expand_complex(res)
        det=1-norm2(B)
        assert det!=0
        inv=(1+norm1(B))/abs(det)
        ratio=inv*(norm1(res)/R+H*R)
        assert ratio.is_Rational and ratio<=F(71,10**6)
        print("disk",i+1,"ratio <=",sp.ceiling(1000000*ratio),"/ 1000000")
    print("Eight disjoint regular disks for target i/30")

def check_binary():
    x=symbols("x")
    r,b=F(1,30),F(1,100)
    # Binary poles ±b with equal masses (r^2+b^2)/2
    P=lambda t: (r*r+b*b)*t/(t*t-b*b)
    for z in [0,sp.sqrt(r*r+2*b*b),-sp.sqrt(r*r+2*b*b),I*r,-I*r]:
        assert sp.simplify(z-P(sp.conjugate(z)))==0
        assert sp.simplify(1-abs(sp.diff(P(x),x).subs(x,z))**2)!=0
    # Neutral control: one real root with length three and two simple roots.
    T=x/(x*x-1)
    second=sp.cancel(T.subs(x,T)-x)
    num,den=sp.fraction(second)
    assert sp.cancel(num/(x**3*(x*x-2))) in [-1,1]
    assert sp.gcd(num,den)==1
    print("Neutral binary control: axial lengths 1, 3, 1")
    # Unit-scale wide front binary
    U=lambda t: 2*t/(t*t-1)
    for z in [0,sp.sqrt(3),-sp.sqrt(3),I,-I]:
        assert sp.simplify(z-U(sp.conjugate(z)))==0
        assert sp.simplify(abs(sp.diff(U(x),x).subs(x,z))) in [0,2]
    # Uniform target disk and radius for the five branches
    radius=F(1,1000)
    assert 4/(F(7,10)-radius)**3<12
    assert F(1,10**5)/radius+12*radius<1
    print("Binary witnesses and uniform five-disk contraction verified")

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check_ring()
    check_binary()
    check_real(F(3,5),F(1,1000),F(1,30),F(1,100))
    check_complex(F(3,5),F(1,1000),F(1,30))
