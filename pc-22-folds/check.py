"""Regression tests for the manuscript. Standard Python, exact rational arithmetic."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

class I:
    """Closed rational interval with four basic operations."""
    def __init__(self,a,b=None):
        self.a,self.b = F(a), F(a if b is None else b)
        assert self.a<=self.b
    def __add__(self,x):
        x=box(x)
        return I(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __neg__(self):
        return I(-self.b,-self.a)
    def __sub__(self,x):
        return self+(-box(x))
    def __rsub__(self,x):
        return (-self)+x
    def __mul__(self,x):
        x=box(x)
        v=[a*b for a,b in product((self.a,self.b),(x.a,x.b))]
        return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=box(x)
        assert x.a>0
        return self*I(1/x.b,1/x.a)
    def __rtruediv__(self,x):
        return box(x)/self

def box(x):
    return x if isinstance(x,I) else I(x)

a,eta,eps=F(1,16),F(1,128),F(1,4096)
r=F(1001,1000)
tau=eps**2

def excess(x,p):
    q=1-x*x
    R=1-a*p*x
    l=a/R+eta*x
    k=l-a*tau/R
    B=1-p*p*q/(r*r)
    L=-2*p*x/(r*r)
    # P^2-H^2 with the exact subtraction at B=1 and k=l factored out.
    return (-4*a*tau/R*(k+l)*B*B
            -l*l*(1-B)*(4*B*B+3*B+1)/B
            -(2*l*(1+B)+L)*L/B)

def graph_test():
    count=0
    for p,x in product((-eps,F(0),eps),(F(i,16) for i in range(-15,16))):
        q=1-x*x
        R=1-a*p*x
        l=a/R+eta*x
        k=l-a*tau/R
        A=r*r/q-p*p
        G=r*r*q
        # Partial derivatives at fixed t, not derivatives along the graph.
        Ax=2*p*l*A+2*r*r*x/q**2
        Gx=2*p*l*G-2*r*r*x
        z2=1/(1+p*p/A)
        # F=t+p*x. Contract ambient Hessian with the graph inverse metric.
        xx=l*A-p*Ax/(2*A)+2*p*p*l
        yy=l*G+p*Gx/(2*A)
        trace=xx*q/(r*r)+yy/G
        assert z2*trace==l*(1+z2)-2*p*x/(r*r)
        P=-2*k*z2
        assert P*P-z2*trace**2==excess(x,p)
        count+=1
    print("Round graph Hessian contractions:",count)
    for p in (-eps,eps):
        n=256
        values=[excess(I(F(2*j-n,n),F(2*j+2-n,n)),p) for j in range(n)]
        # -D/(16*pi) = r^2/8 integral_{-1}^1 (P^2-H^2) dx.
        val=sum(values)*r*r/(4*n)
        assert val.a>0 if p>0 else val.b<0
        factor=10**9
        print("10^9 times -D/(16 pi), p =",p,"in",
              (val.a*factor//1,-((-val.b*factor)//1)), "outward bounds", n, "intervals")

def collar_test():
    count=0
    for R in (F(1,20),F(1,3),F(1,2),F(9,10),F(1),F(3,2),F(2),F(5),F(50)):
        psi=3*R*R/(1+2*R*R)
        dot=2*psi/(1+2*R*R)
        f=2*a*psi/R
        belt=F(1,2)<=R<=2
        tilts=([F(0)] if belt else ([F(-1,10),F(0)] if R<1 else [F(0),F(1,10)]))
        for d,z,H,beta in product(tilts,(F(i,10) for i in range(-10,11)),
                                 (F(-2),F(0),F(2)),([F(0),F(1,2),F(1)] if belt else [F(0)])):
            l=a*(1+d)/R
            ft=2*a*a*(dot-psi)/R**2
            k=a*beta*psi*(2-psi)/R
            P=-k + k*(1-2*z*z)
            div=f*l+(ft*(1-z*z)+f*l*z*z)
            B=2*div-f*f*z*z-P*P
            assert B==((4*f*l-f*f)*z*z+2*(ft+f*l)*(1-z*z)-4*k*k*z**4)
            assert B>=0 and (B==0)==(R==1 and abs(z)==1 and beta==1)
            assert H*H-P*P==(H-f*z)**2+B+2*(H*f*z-div)
            if belt:
                assert l*(1+z*z)-H*z==l*(1-z*z+2*(1-psi)*z*z)-(H-f*z)*z
            count+=1
    print("Radial field, tilt and square-completion cases:",count)

def sign_test():
    # Original unsigned zero set includes a reverse-facing sheet.
    for z in (1,-1):
        H=2*a*z
        assert (H-2*a*z)**2==0
    assert sum([1,-1,1])==1 and sum(abs(v) for v in [1,-1,1])==3
    # Round sphere, V=-2 cos(theta), north and south poles.
    # Laplacian of V equals 4 cos(theta).
    vals=[2*a/(1-2*a*a*x)-4*a*x/(1-2*a*a*x)**2 for x in (1,-1)]
    assert vals[0]<0<vals[1]
    # At R=1, z=0 the radial-field angular term alone pays for the tilt.
    # On a reversed tangent plane replacing z by |z| breaks the identity.
    z,H=F(-1),-2*a
    assert (H-2*a*abs(z))**2==16*a*a
    l=a  # each principal curvature of a leaf at R=1
    assert l*(1+z*z)-H*z==0 and l*(1+z*z)-H*abs(z)==4*a
    ft=2*a*a*(F(2,3)-1)
    z=F(0)
    B=2*(ft+2*a*l)*(1-z*z)
    assert B==8*a*a/3
    print("Signed count, reverse sheet and opposite pole signs: OK")

if __name__=="__main__":
    graph_test()
    collar_test()
    sign_test()
