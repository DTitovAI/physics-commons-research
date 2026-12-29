"""Rational constants, square completion and scalar certificate."""
from fractions import Fraction as F

def check(x):
    if not x: raise ArithmeticError("certificate")

lam=F(2,13)
a=1-lam/2
b=3*lam/2
alpha=F(2,3)+lam
beta=1+lam
check(4*b==a and 3*a+b==3 and beta==a+b)
check(F(2,3)*a-a*a*F(3,2)/(9*b)==0)
check(a+(a+b)/2==F(3,2))
# (5) after moving the completed squares to the other side.
# Degree at most 2 in each of B,p^2,m,Tphi, after multiplication by phi^2.
# Direct check on a rational grid after cancelling the common denominator.
for B in map(F,range(1,6)):
    for X in map(F,range(5)):
        h=(2*B+X)/3
        for m in map(F,range(5)):
            for u in map(F,range(5)):
                lhs=2*B-X+(a+b*m)*u*u/h-2*(a*u+m*(b+a*B/(3*h))*u)
                rhs=a*(u-h)**2/h+b*m*(u-h-a*B/(3*b))**2/h+m*B*(2*a/3-a*a*B/(9*b*h))
                # This combination has zero spatial mean.
                rem=(2-2*a/3)*(B-m*B-X)+(b/3)*(X-m*X)
                check(lhs-rhs==rem)
print('square expansion: 625 grid evaluations including the mean-zero remainder')
v0=3*alpha/(4*beta)
C=F(3,2)*v0**3*(alpha-beta*v0)
check((v0,C)==(F(8,15),F(2048,43875)))
check(2+3*alpha/2==3*(1+beta)/2==F(42,13))
K=F(14493,25000)
P=lambda v:3*v**4/2-2*v**3+K*v-C
d=lambda v:6*v**3-6*v**2+K
x,y=F(8733,10000),F(874,1000)
check(v0<F(2,3)<x<y and min(P(v0),P(F(2,3)))>0)
check(d(x)<0<d(y) and P(x)+d(x)*(y-x)>0)
print('threshold',v0,'constant',C,'tangent margin',P(x)+d(x)*(y-x))
t=F(4,5)
check(1+t==F(9,4)*t)
check((1-t**3)/3+3*t**3/4==F(41,75))
check(F(41,75)<K<F(48863,80000)<F(1206964,1583631))
print('restricted sharp',F(41,75),'unrestricted upper',K)
