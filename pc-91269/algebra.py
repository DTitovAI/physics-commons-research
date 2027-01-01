"""Exact checks of polynomial/rational identities in §§1-5. Run with SymPy."""
import sympy as sy

def check(name, value):
    assert sy.cancel(value)==0, name
    print(name, "OK")

w,z,a,p,q,d,j,x,y1=sy.symbols('w z a p q d j x y1')
B=a+p
n=z+a*q
N=B-2
lam=N-a*q-d
u=w-z
F=a+1+w*p
D=z+w*lam
e=w+a+1
dw=w*(2+u+lam)
da=a*u-w*p
db=-B*lam
dz=q*(a*u+w*p)
speed={w:dw,z:dz,a:da,p:db-da,q:-2*u*q,d:-d*(u+lam)}
def dot(f):
    return sum(v*sy.diff(f,k) for k,v in speed.items())

check("n constant",dot(n))
check("radial Riccati",dw-(w*w-n*w+w*(B-d)))
check("product a",da-(-w*B+a*(2*w-z)))
check("identity (9) reduction",n*(z-w*q)-q*(w+a)*u-(z**2-w*w*q+a*q*(2*z-w-w*q)))
M=dot(e)-e+2*F
check("M",M-(e*u+D+F))
ry=w*(w+B)/e
logf=-F/e
check("log f",w-1-ry-logf)
b=(a+w*p)/(w*B)
check("g/f",1-a/(w*B)*(ry-w+1)/b-w/e*(1+p/(a+w*p)))
# r^2 K f^2, using r^2 V=wB, T r^2=d*w (product of d and w)
S=(w-1)**2+n-1+2*w*B+q*a*a-w*d
check("K",S-M-(n-1)*e)
check("K derivative",dot(S)-2*S-2*logf*S-2*ry*M)
C0=N*F+(a-p)*D
D0=(a*q+d)*F-(p-1)*z
check("C0-D0",C0-D0-e*lam-(a-1)*D)
for label,inc in [('base',sy.Integer(0)),('q',N*q/n),('extra',(1-2*a/p)/w)]:
    Htheta=w*(w+2+inc)/e**2
    C=e**2/w*(dot(ry)-ry-Htheta*M)
    DD=C-e**3/(2*w)*(dot(Htheta)+2*logf*Htheta)
    check("C "+label,C-C0+inc*M)
    check("D "+label,DD-D0+inc*F+e/2*(dot(inc)+inc*(lam+u)))
    if label=='q':
        check("reverse q reduction",DD-D0+inc*F-q*e/n*(lam+N*u/2))
    if label=='extra':
        check("reverse extra reduction",DD-D0+inc*(F-e)-e*dot(a/p)/w)
check("j derivative",dot(a/p)-(1+a/p)*(a/p*(u+lam)-w))
check("forward factor",logf+dw/w-dot(e)/e-(u+(a+1)*(1+lam))/e)
check("g derivative comparison", (u+(a+1)*(1+lam))*(w+1)-(1+u+lam)*e-a*D)
check("excess",w*(1+1/(w+j))**2-w-2-(w*(1-2*j)-2*j*j)/(w+j)**2)
def poly(label,formula):
    f=sy.Poly(formula.subs({w:sy.Rational(2,3),p:4+2*x+y1,a:2+x}),x,y1)
    assert all(c>=0 for c in f.coeffs()) and f.TC()==sy.Rational(5,6)
    print(label, f.as_expr())
c=sy.Rational(3,2)
poly('C reserve',N*(a+1)+w*(p-a)*(p-1)-w-3*a-p-c*(a+1))
poly('D reserve',(p-a)*(a+1)+w*(p*(p-a)-p+1)-(p-1)-c*e)
check("Hessian cross term",w+1-a/(w*B*b)-w*(1+p/(a+w*p)))
check("Hessian scalar term",(w-1)**2+n-1+w*d-q*a*a+2*(2*(w-1)-n+1)+2-2*e*ry+S)
print("SymPy",sy.__version__)
