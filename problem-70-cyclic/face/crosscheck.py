"""Independent scaling check of polynomial identities and negative examples."""
import sympy as sp
from slack import numerators
from edge import projected,l as data,w
from itertools import product
s,h,u,v=sp.symbols("s h u v")
rt=sp.sqrt(17)
t=(1+rt)/4
k=t/2
def decode(poly):
 return sum((m+2*t*n)*s**i*h**j*u**a*v**b for (i,j,a,b),(m,n) in poly.items())
def zero(x):assert sp.expand(x)==0
# Use the written rational formulas first.
l=sp.Matrix([1,s,h])
J=sp.eye(3)-sp.ones(3,3)/3
H=(1+t/2)*sp.diag(1,s*s,h*h)+sp.diag(0,0,t*h*h)-t*l*l.T/2
V=J*H*J
a=1+s*s+h*h
f=s+h+s*h-h*h
q=(rt-3)/2
zero(a-t*f-(2+t)/4*(1-s)**2-(1+t)*(h-q*(1+s)/2)**2)
for i,j in [(0,1),(0,2),(1,2)]:
 z=projected(i,j)
 zero(decode(z.coefficients())-36*V[i,j])
 for C,c in [(-6*z,-3*V[i,j]),(3*(9*(4+w)*data[i]*data[j]+z),3*((1+t/2)*l[i]*l[j]+V[i,j])/2)]:
    zero(decode(C.coefficients())-72*c)
    zero(decode((875*C-612).coefficients())-180000*(7*c/20-sp.Rational(17,5000)))
print('Three projected entries, six weight caps and all margin scales agree symbolically')
# For the row allocation check G and the unsquared radical contribution to F.
# Check F=G^2-Z with Z derived from the model and the exact coefficient data.
a1,a2=(1+s)/2,(1+h)/2
A1,A2=1+t*a1,1+t*a2
B1,B2=1+t*(1-a1),1+t*(1-a2)
A=A1*A2
D=(1+t)*B1*B2
z1,z2=u*v,u*(1-v)
C=(1-u)*B1*B2+(1+t)*(z1*B2+z2*B1)
E=a1*(1-a1)*z1*A2+a2*(1-a2)*z2*A1
w1,w2=a1*(1-a1)*(1-z1),a2*(1-a2)*(1-z2)
N=40*2**19
# Expand the radical term once over QQ(sqrt(17)).
R=sp.Poly
def polynomial(arg):return R(arg,s,h,u,v,extension=rt)
def direct(poly):
 return R.from_dict({i: m+2*t*n for i,(m,n) in poly.items()},s,h,u,v,extension=rt)
Z=polynomial(2*N*k*t**2*C*A)**2*polynomial(w1*w2)
for i,r in enumerate((s,h,u)):
 G=(1-k**2)*((1-r*r/40)*D*A-t*t*C*E)-t*t*C*A*(w1+w2)
 g,F=numerators(i,1,40)
 p=polynomial(N*G)
 assert direct(g)==p
 assert direct(F)==p**2-Z
print('Three full pairs of polynomials agree over the exact number field')
# Deliberately unrotated balanced case remains a strict bottleneck.
c=sp.Rational(1,2)
D0=t**2/(2*(1+t)*(1-t/2))
zero(sp.cancel(sp.together(D0-1),extension=rt))
print('Balanced equality at the endpoint checked')

# Exact scope control: antisymmetric space plus a flat maximally entangled line.
I=sp.eye(9)
o=sp.eye(3).reshape(9,1)
swap=sp.Matrix(9,9,lambda i,j:int(i==3*(j%3)+j//3))
p0=(I-swap)/2+I[:,8]*I[:,8].T
P=(I-swap)/2+o*o.T/3
pt=lambda M:sp.Matrix(9,9,lambda i,j:M[3*(i//3)+j%3,3*(j//3)+i%3])
def tr2(M):
 return sp.Matrix(3,3,lambda i,j:sum(M[3*i+k,3*j+k] for k in range(3)))
assert P*P==P and P.trace()==4
assert tr2(P)==tr2(swap*P*swap)==sp.eye(3)*sp.Rational(4,3)
assert tr2(p0)==sp.diag(1,1,2)
assert pt(P).eigenvals()=={sp.Rational(-2,3):1,sp.Rational(1,6):3,sp.Rational(5,6):5}
v=sp.Matrix([1,sp.I,0])
V=v*v.H/2+sp.diag(0,0,1)
x=V.reshape(9,1)
assert V.rank()==2 and (x.H*x)[0]==2
assert (x.H*pt(P)*x)[0]==sp.Rational(-2,3)
assert ((5/t-sp.Rational(4,3))/8)<sp.Rational(1,3)
print("Scope control: marginals, spectrum and rank-two witness passed")
