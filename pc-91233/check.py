"""Exact local algebra checks for PC-91233. No external packages."""
from fractions import Fraction as F
from itertools import product
assert __debug__
vals=[F(i,3) for i in (-5,-1,0,2,7)]
n=0
# Literal spatial derivatives D=x^2 H, y=log x + R.
for h,j,k,l,r,w in product(vals,repeat=6):
    x=F(3,7)
    dx=x*(2*h+j)
    dxx=2*h+3*j+k
    lhs=x*x*(l+r*j)-(x*x*dxx+x*w*dx)+dx*dx
    rhs=x*x*(l-k-(3-r)*j-2*h+(2*h+j)**2-w*(2*h+j))
    assert lhs==rhs
    n+=1
print("moving deficit residual",n)
# Difference divided by x, with d the drift divided by x
n=0
for h,j,k,l,r,w in product(vals,repeat=6):
    x=F(9,4)
    dx=h+j
    dxx=(j+k)/x
    assert (x*(l+r*j)-x*x*dxx-w*x*dx)/x==l-k-(1-r+w)*j-w*h
    n+=1
print("matched perturbation residual",n)
# Test the square completion and the effect of a quadratic adjustment.
n=0
for m in (F(11,10),F(4,3),F(2)):
    for a,p,B1,B2,z in product(vals,vals,vals,vals,[F(1,5),F(5)]):
        gp=m*p+2*a*z
        raw=m*(B1*p-p*p)+6*a*z*z-2*a*z*z-B2*gp+gp*gp
        lin=B1-B2+4*a*z
        expanded=m*(m-1)*p*p+m*lin*p+z*z*(4*a-2*a*B2/z+4*a*a)
        assert raw==expanded
        floor=z*z*(4*a-2*a*B2/z+4*a*a)-m*lin**2/(4*(m-1))
        assert raw>=floor
        n+=1
print("endpoint correction and square completion",n)
# Failure controls: decreasing the multiplier breaks the quadratic sign,
# while dropping the perturbation leaves a negative minimum for unequal drifts.
assert F(3,4)*(F(3,4)-1)<0
m=F(3,2)
p=-1/(2*(m-1))
assert m*(m-1)*p*p+m*p<0
print("both negative controls detected")
