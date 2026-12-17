"""Numerical controls for PC-5920. No turbulence simulation or experimental data."""
from math import pi,sin,cos,fsum,sqrt,exp
def w(x):
    return exp(4-1/((x-1)*(2-x))) if 1<x<2 else 0.
def integ(p,n):
    return fsum(w(1+(j+.5)/n)/(1+(j+.5)/n)**p for j in range(n))/n
C=-4/pi**2
I=integ(2,8192)
J=integ(1.5,8192)
assert abs(I-integ(2,16384))<1e-12
assert abs(J-integ(1.5,16384))<1e-12
print("sheet density coefficient",C)
print("test weight integrals",I,J)
for K in (32,128,512,2048):
    shell=[[],[],[]]
    for n in range(K,2*K+1):
        a=(8/(pi*n)**2 if n%2 else 0.)
        v=n**(-1.5)
        for b,rho in enumerate((0.,-.5,a/v)):
            assert -1<=rho<=1
            # Continuous cosine-sine weights after averaging a common shift.
            assert abs(rho**2+sqrt(1-rho*rho)**2-1)<1e-14
            shell[b].append(w(n/K)*(-a+rho*v))
    A,B,D=[fsum(q) for q in shell]
    print("K",K,"K*sheet",K*A,"sqrt(K)*proportional",sqrt(K)*B,"K*cancelled",K*D)
    assert abs(D*K)<1e-13
    if K>=128:
        assert abs(K*A-C*I)<1e-8
        assert abs(sqrt(K)*(B-A)+.5*J)<1e-8
# An independent circular crossing integral. A horizontal jump is
# orthogonal to the sheet normal. Use a deliberately tilted sheet.
n=16384
es=[(cos(2*pi*(j+.5)/n),sin(2*pi*(j+.5)/n)) for j in range(n)]
factor=fsum(abs(.6*y) for x,y in es)/n
odd=fsum(.6*y*x for x,y in es)/n
print("tilted normal, second and third angular factors",factor,odd)
assert abs(factor-1.2/pi)<1e-8 and abs(odd)<1e-14
# The overlap lower bound exponents and the admissible threshold.
from fractions import Fraction as Q
q,gamma,alpha=6,Q(1,2),Q(1,10)
assert gamma>alpha*(q-2)
assert 1-gamma/(q-3)==Q(5,6)
print("Controls passed.")
