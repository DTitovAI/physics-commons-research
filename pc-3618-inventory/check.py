"""Selected numerical and rational checks for the material-inventory bound."""
import math as m
import cmath as cm
from fractions import Fraction as F

def moment(u, f):
    b = 1-f*(1-u)
    return b, f*u/b, f*(1-u/b), f/(u*(b-u))

def cert(u, f):
    b, m0, mb, D = moment(u,f)
    assert m0+mb==f and m0+mb/(1-b)==1
    assert -m0/u+mb/(b-u)==0
    assert m0/u**2+mb/(b-u)**2==D
    C=(1-u)/(u*(b-u)**2)
    c=C*(1-b)**2/(1-u)**2
    a=C
    # Compare the residue at s=0 after evaluating the identity there.
    B=u*(a-c-1/u**2)
    assert a*f-c==D
    for j in range(101):
        s=F(j,101)
        if s==u:continue
        gap=1/(s-u)**2-(a+B/(s-u)-c/(1-s))
        assert gap==C*s*(s-b)**2/((s-u)**2*(1-s)) and gap>=0
    for n in [F(j,17) for j in range(18)]:
        t=f/(1-(1-f)*n)
        assert f<=t<=1 and (1-t)*f/t==(1-f)*(1-n)
        assert 1-f/t==(1-f)*n
for f in [F(1,8),F(1,2),F(7,10),F(9,10)]:
    for u in [F(1,6),F(1,2),F(8,9)]:cert(u,f)
print("12 exact moment certificates, each with 101 test points and 18 polarization budgets")

def K(t,c):return t*c/(1+(1-t)*c)
def A(y):return y/(1+y/3)
c=-2+0.3j
ratio=abs(A((.3*K(.35,c)+.35*K(1,c))/.65)/A(K(.7,c)))
assert .077<ratio<.079
print("static amplitude ratio at f=0.7 and chi=-2+0.3i: %.9f"%ratio)
# The sector tangent inequality fails outside its hypotheses.
def off(s,c):return (c.real+abs(c)**2*s)/abs(1+c*s)**2
assert off(.1,1j)>off(0,1j)

def branch(w):
    return cm.sqrt(w-1)*cm.sqrt(w+1)
def dual(t,y):
    w=t+1j*y
    return (w/branch(w)).real-1+(m.atan((1-t)/y)+m.atan((1+t)/y))/m.pi
def integral(t,y,n=4096):
    a=0
    for j in range(n):
        x=m.pi*(j+.5)/n
        z=1/(t-m.cos(x)-1j*y)
        a+=m.cos(x)*z.real+m.sin(x)*z.imag
    return a/n
errors=[]
for y in [.04,.2,1.]:
    for t in [-3,-1,-.45,0,.92,1,1.4,4]:
        direct=integral(t,y)
        assert direct>=0
        errors.append(abs(direct-dual(t,y)))
assert max(errors)<2e-6
print("24 dual checks against midpoint quadrature, max discrepancy < 2e-6")

def chi_scale(u,f,h):
    b,m0,mb,D=moment(u,f)
    # semicircle integral outside the band on the real axis
    w=(1-u)/h
    mass=D*h*h/4
    budget=(D*h/2)/(w+m.sqrt(w*w-1))
    db=(mass-budget)*(1-b)/b
    dm=-mass-db
    assert min(m0+dm,mb+db)>0
    assert abs(m0+dm+(mb+db)/(1-b)+budget-1)<1e-12
    gamma=h*h
    def amp(x):
        k=m.sqrt(u+h*x)
        z=k*k+1j*gamma*k
        w=(z-u)/h
        g=-m0/z+mb/(b-z)
        term=(D*h/2)*(branch(w)-w)
        adjusted=g-dm/z+db/(b-z)+term
        return k*k*abs(A(g)),k*k*abs(A(adjusted)),term,z
    # Direct evaluation of a finite atomic laminate at five test points.
    n=max(1023,int(23/h))
    knots=[(u+h*m.cos(m.pi*j/(n+1)),D*h*h*m.sin(m.pi*j/(n+1))**2/(2*(n+1))) for j in range(1,n+1)]
    for x in [-1,-.3,0,.6,1]:
        _,_,term,z=amp(x)
        check=sum(mass/(s-z) for s,mass in knots)
        assert abs(term-check)<1e-8*h
    samples=[amp(j/1024)[:2] for j in range(-1024,1025)]
    raw=max(a for a,_ in samples)
    adj=max(a for _,a in samples)
    return raw/(u*D*h),adj/(u*D*h/2),(raw/adj)**2
print("halfwidth    pair/(u D h)   adjusted/(u D h/2)   sampled power ratio")
vals=[]
for h in [.04,.01,.0025,.000625,.00015625]:
    vals.append(chi_scale(.5,.5,h))
    print("%.8f   %.8f       %.8f             %.8f"%(h,*vals[-1]))
assert abs(vals[-1][1]-1)<.03 and abs(vals[-1][2]-4)<.22

# Homogeneous ball, electric dipole term from the exact radial solution.
def ps(x):return m.sin(x)/x-m.cos(x)
def dp(x):return m.sin(x)-ps(x)/x
def zi(x):return ps(x)-1j*(m.cos(x)/x+m.sin(x))
def dz(x):return cm.exp(1j*(x-m.pi/2))-zi(x)/x
def electric(x,n):
    return (n*ps(n*x)*dp(x)-ps(x)*dp(n*x))/(n*ps(n*x)*dz(x)-zi(x)*dp(n*x))
for x in [.05,.025,.0125]:
    a=electric(x,2)
    vol=4*m.pi*x**3/3
    predicted=vol**2*1.5**2/(6*m.pi)
    observed=6*m.pi*abs(a)**2
    assert abs(observed/predicted-1)<x*x
    print("electric sphere term / leading cross section, kR=%.4f: %.8f"%(x,observed/predicted))
x=.0002
delta=3*x*x+8*x**3/9
err=m.sqrt(1.5)*2*((3*x+9*delta)/(1-3*delta)+3*x)
w=(m.atan(2)-m.atan(1))/m.pi
A0=1.5/(1+3*m.exp(x))**2
N=4
assert 2048*3*(N+1)*(2*x)**(N-1)/m.factorial(N-1)<=w*w*A0
assert err<.002943 and (2-err)**2>3.988 and (2+err)**2<4.012
print("fixed-input old floor %.9g, new bracket %.9f %.9f"%(6*w*w*A0*A0/(256*(N+1)**2),(2-err)**2,(2+err)**2))

print("PASS")
