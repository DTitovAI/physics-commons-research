"""Optional independent polynomial expansion. Run with SymPy installed."""
from sympy import I, Matrix, Rational, eye, symbols, trace, diag, expand, factor, cancel, rem

# The root numerator in a real meridian, before the two Kraus weights.
X = Matrix([[0,1],[1,0]])
Y = Matrix([[0,-I],[I,0]])
Z = diag(1,-1)
mats = [eye(2), X, Y, Z]
x,z,a,b,d = symbols("x z a b d", real=True)
rho = (eye(2)+x*X+z*Z)/2
T = (1+d)*eye(2)-a*x*X-b*z*Z
M = Matrix(4,4,lambda i,j: expand(trace(rho*mats[j]*T*mats[i])))
target = [1+d-b+(b-a)*x*x, 1+d+b-(a+b)*x*x,
          1+d+b+(a-b)*x*x, 1+d-b+(a+b)*x*x]
for j in range(4):
    assert expand((M[j,j]-target[j]).subs(z**2,1-x*x))==0
for (i,j),t in zip([(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],
                   [(1+d-a)*x,(a-b)*x*z,(1+d-b)*z,(1+d+b)*z,(a+b)*x*z,(1+d+a)*x]):
    assert expand(M[i,j]*M[j,i]-t*t)==0
    assert M[i,j]==0 or cancel(M[i,j]/t) in [1,-1,I,-I]
print('Pauli contraction: four diagonal and six off-diagonal identities verified')

u,v,g = symbols("u v g")
A=a*a
D=A-b*b
c=u+v-2*u*v
w=u*(1-u)*v*(1-v)
H=1-b*b-D*c
R=2*g*g-H
W=1+2*g+R
p=u-v
l=1-u-v
o=(1+2*a+b)/4
r=(1-b)/4
t=(1-2*a+b)/4
def f(j,k=0):
    return j*j+2*j*g+R+2*j*k*c+k*k*p*p+k*(2*g*c+4*D*w/g)
E=(o*o*f(1-b,b-a)+r*r*(f(1+b,-a-b)+f(1+b,a-b))+t*t*f(1-b,a+b)
   +2*r*(o*f(1-a)+t*f(1+a))*p +2*(o*t*f(1-b)+r*r*f(1+b))*l
   +2*(o*r*(a-b)**2+r*t*(a+b)**2)*p*l)
B=R*(W+A*p+b*b*l)/2
L=(1-b)*(1+b-2*A)
C=(1-b*b)*(1-2*A)
G=A*(A-2*b*b+2*b-1)
P=(C+L*g + v*G+u*((1-v)*D*(12*b*b-7*A)/5-v*D*(A+b*b-1))
   +Rational(12,5)*D**2*u*u*(1-v))
U=P+(Rational(6,5)*H+v*(2*A+b*b-1))*D**2*u*(1-u)*(1-v)/g**2
num=cancel(g**2*(B-E-Rational(6,5)*R*(H-g*g)-v*U))
assert rem(num,g**4-H*g*g+D**2*w,g)==0
assert factor(G-D*(A+b*b-1)-b*(1-b)*(2*A-b*b-b))==0
print('Corrected gap modulo the determinant quartic and corner (1,1): verified')
# Projection P uses twice the Gram numerator with d set to zero.
# Replace every j+d+k x^2 by j+k x^2 in both factors of the product.
def f0(j,k=0):
    return j*j+2*j*k*c+k*k*p*p
pp=4*(o*o*f0(1-b,b-a)+r*r*(f0(1+b,-a-b)+f0(1+b,a-b))+t*t*f0(1-b,a+b)
   +2*r*(o*f0(1-a)+t*f0(1+a))*p +2*(o*t*f0(1-b)+r*r*f0(1+b))*l
   +2*(o*r*(a-b)**2+r*t*(a+b)**2)*p*l)
M0=1-b*b
dprod=H**2-4*D**2*w
for aa,V in [(b,b*(1-b)**2/(2*(1+b))),((1+b)**2/4,(1-b)**2/8)]:
    poly=2*dprod-pp-4*v*M0*((1+b*b-2*A)/2+D*u/2-V*v)
    assert factor(poly.expand().subs(a**4,aa**2).subs(a**2,aa))==0
env00=o**2+2*r**2+t**2
env11=2*r*(o+t)
env33=2*(o*t+r**2)
assert expand((1+A*p+b*b*l)/2-(env00+env11*p+env33*l)+(2*A+b*b-1)*v/2)==0
assert expand(2*(1-b*b-D*x**2)-4*sum(y0**2*tr.subs(d,0)
             for y0,tr in zip((o,r,r,t),target))-L)==0
print('Petz comparison: support overlap, raw overlap and leakage verified')
