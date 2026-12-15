"""Exact checks of identities used in the repair after Eq. (12), review #1135."""
from sympy import Matrix, Rational as Q, cancel, expand, eye, simplify, sqrt, symbols, zeros

if not __debug__:
    raise SystemExit("Run with assertions enabled")

a, b, u, v = symbols("a b u v", real=True)  # u,v here denote moduli
D = Matrix([[a,b],[-b,a]])
x, d = a*a+b*b, a*a-b*b
K = D/d
I = eye(2)
L = I+K*D
assert (K*K.T - (x/d**2)*I).applyfunc(cancel) == zeros(2)
assert (L*L.T - K*K.T - (3-x*(1-x)/d**2)*I).applyfunc(cancel) == zeros(2)
print("Equation (12): helper Gram and trace coefficient identities verified")

p = Q(2,27)
r = sqrt(Q(2,3))
tr = 2-u**2-v**2
assert expand(tr-(1-u**2*v**2)-(1-u**2)*(1-v**2)) == 0
assert expand(2*(1-u*v)-tr-(u-v)**2) == 0
# The balanced example refutes the scalar comparison alone.
assert 1-r**2 == Q(1,3) and 2*(1-r) > Q(1,3)
assert sqrt(p)/Q(1,3) == r
print("Reversed trace comparison witnessed and AM-GM identity verified")

X, z, t = symbols("X z t", positive=True)  # z = d^2, t = |uv|
# For X <= 1/3, t >= r and t^2 >= p/z the gaps below are nonnegative.
gap = (Q(1,3)-X)*(Q(2,3)-X)
assert expand(3*p-X*(1-X)-gap) == 0
assert cancel(3-X*(1-X)/z-3*(1-p/z)-gap/z) == 0
assert simplify(2*(1-p/z)/(1+r)-2*(1-t)
                -2*((t**2-p/z)+(1-t)*(t-r))/(1+r)) == 0
# Only cancel for z > p.
bound = 2/(3*(1+r))
assert simplify(bound*3*(1-p/z)-2*(1-p/z)/(1+r)) == 0
cap = simplify(bound*(Q(1,3)/p+1/sqrt(p))/2)
assert cap == Q(3,2) and (2*r)**2-cap**2 == Q(5,12)
print("Interior: permanent cap 3/2, squared separation 5/12")
assert cancel(3-X*(1-X)/p-gap/p) == 0
print("Boundary d^2 = 2/27: coefficient factors as (1/3-x)(2/3-x)/(2/27)")
