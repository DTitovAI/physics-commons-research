"""Exact checks of uniform margins in the written construction."""
from fractions import Fraction as F
from math import atan, degrees
if not __debug__:
    raise SystemExit("Assertions must be enabled")

d, K, Q, L = F(1,20), F(9,5), F(1,5), F(805,1000)
plo, phi = F(31,10), F(22,7)
def positive(name, x):
    assert isinstance(x,F) and x>0, (name,x)
    print(name, str(x), ">", int(10**8*x)/10**8 if x.denominator>10**8 else 0)

positive("same-sign floor", Q-4*d*d)
positive("large single", F(1,2)-4*d*d/Q-(d**4+6*d*d)/(Q*Q))
positive("large mass", F(1,4)-56*d*d-d**4)
H = 16*d*d+4*phi*d*(K-d)+(K-d)**2*d*d/(1+d*d)
J = 2*plo*d*(K-d)/(1+d*d)
positive("template length", F(1148,1000)-H)
positive("column drain", J-F(541,1000))
H,J = F(1148,1000),F(541,1000)
positive("residual lower", (1-2*K*d-3*d*d)/(1+d*d)-L)
positive("available top-up", L-(1+H-J)/2)
p = L-F(1,2)-3*d*(K-d)
assert p==F(425,10000)
C = (1+H)/2+p+H+1-L
positive("orientation length", F(246,100)-C)
positive("outer charge", F(192,100)-(C-J))
C,charge = F(246,100), F(192,100)
positive("outer erasure", (1+K*K)/(2*(1+d*d))-charge)

def uniform(name,t,linear,square,extra):
    a = 1/(1+d*d)-square
    b = -linear
    c = 1/(1+d*d)-charge-F(3,2)-extra
    # Expand at t. All three coefficients must be positive.
    for i,x in enumerate([a*t*t+b*t+c,2*a*t+b,a]):
        positive(name+" coefficient "+str(i), x)
uniform("first (extra 0.015)",K,(2+2*phi)*d,6*d*d,F(15,1000))
uniform("later",2*K,(6+2*phi)*d,F(22,3)*d*d+F(1,12),F(0))
positive("layer count",4*K*K-12)
positive("inner mass",F(1,4)-2*C*Q*Q-3*d*d)
q=d/K
assert q==F(1,36)
positive("outer mass",F(1,4)-(4*C+3)*q*q-(6+4/(K*K)+64*d*d/3)*d*d-4*phi*q*d*d)
for power in range(2,41):
    eta = F(2,3)+F(1,2**power)
    q = min(d*d/2,(3*eta-2)/(2*(2-eta)))
    assert eta*(1+2/(1+q))>2 and 0<q<d*d
print("39 Eberhard examples. Radius in degrees (display only): %.9f"%degrees(2*atan(float(d))))
