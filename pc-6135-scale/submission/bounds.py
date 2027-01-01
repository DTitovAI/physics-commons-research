"""Rational side conditions for window.md and robust.md, including proof endpoints."""
from fractions import Fraction as F
from math import factorial

def need(ok):
    if not ok:
        raise ArithmeticError("side condition")
def upper_exp(x):
    terms=[F(x**j,factorial(j)) for j in range(33)]
    return sum(terms)+terms[-1]*F(x,33)/(1-F(x,34))
def poly(x,L,H):
    return sum(F(x**j,factorial(j)) for j in range(L,H+1))
for u in (4,8):
    need(4*poly(u,4,6)>upper_exp(u))
need(F(4,7)/(1-F(4,8)) < 1+F(6,4))
need(poly(8,0,3) < poly(8,4,4))
need(1-F(51,12)*F(4,18) > F(1,20))
need(1-F(3,12)*F(16,3)/18>F(1,20))
print("Cumulative pressure retains at least 1/20 of the matched 12-6 excess.")
# Hexagonal rings, m >= 2
def tail(p):
    return F(1,2**(p-1))+F(1,(p-2)*2**(p-2))
need((6*tail(3))**2*F(4,3)**3 < 7**2)
need(6+6*tail(4)*F(4,3)**2 < 16)
need(6+6*tail(6)*F(4,3)**3 <= F(20,3))
d=F(19,20)
need(6*d**-12*(6-F(20,3)*d**6)>F(26,3)*d**-4+F(1,2))
need(36*(F(1,27)-F(1,729))>F(1,2))
need(F(25,16)/d**2 < F(7,4))
y=F(11,10)
need(42-24*y**3-2*y**5-y**8>0)
need(3*(2-2*y**-3)*F(16,25)**4>F(1,12))
print("Shell sums, pressure bracket, support and unique pair well pass.")
# Trapezoid and spacing examples
need((F(3,10)+F(1,10))/16==F(1,40))
need(F(10,16)<1)
need(F(102+50+1,100)<F(25,16))
need(F(78+10+1,100)<d*d and F(78+40-1,100)>1)
t=F(49,50)
need(6-F(20,3)*t**6>t**14/16)
need(t**14/(16*6*F(20,3))>F(1,1000))
print("One sign changes the bulk by 3/40, opposite slopes move d apart by > 1/500.")
# Check bounds in the Hermite construction with elementary lower bounds for exp.
need(F(34,100)*F(22,7)<F(107,100) and F(54,100)*F(22,7)<F(17,10))
# 9 exp(8-6.3n)+15 exp(4-2.3n) <= 24 exp(4-2.3n)
# ratio below 1/2. For n>=72 replace 2.3 by 2.9.
def exp_lower(x):
    return sum(x**j/factorial(j) for j in range(200))
need(48*10**15<exp_lower(F(23,10)*25-4))
need(48*10**30<exp_lower(F(29,10)*72-4))
need(112*10**12<exp_lower(F(29,10)*23-4))
print("Omitted samples, tail samples and weighted second derivative pass.")
print("PASS. Rational checks of scalar bounds only.")
