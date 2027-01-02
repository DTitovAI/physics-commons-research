"""Scalar proof checks for PC-6135. No floating point operations or third-party modules."""
from fractions import Fraction as F
from math import factorial, prod

def require(x):
    if not x:
        raise ArithmeticError("failed inequality")

def gamma_bound(a, omega):
    # Square of the gamma ratio, first 16 factors and exponential tail.
    v = prod(1 + F(omega**2)/(a+j)**2 for j in range(16))
    return v/(1 - F(omega**2,16))

require(gamma_bound(F(1),2) < 49)
require(gamma_bound(F(3,2),1) < F(12,5))
require(1 + F(16,81) < F(11,10)**2)
log_margin = 2 - F(7,4)*F(11,10) - F(11,450)
require(log_margin >= F(1,20))
require(F(16,9)*F(12,5)*F(1,5)*F(85,81) < F(19,20)**2)
print("Both gamma bounds and the frequency-2 and frequency-1 margins passed.")
print("Uniform normalized frequency-2 lower bound before damping:", log_margin)

# Worst case is at a=5/4 for the increasing first-derivative expressions.
a = F(5,4)
require((2*a-F(14,100))**2 > a*a+4)
require((2*a-a*F(13,400))**2 > F(17,16)*(a*a+4))
require(F(3,2)*F(5,2)/50 < F(1,2))
require(2-F(13,400) > 0 and (2-F(13,400))**2 > F(17,16))
# log(2) by atanh(1/3), including an explicit tail bound.
lo = 4*(F(1,3)+F(1,81))
hi = lo + F(4,5*3**5)*F(9,8)
require(F(4,3) < lo < hi < F(7,5))
require(F(4,3)-F(4,3)**3/6 > F(9,10))
require((2+F(9,10)-F(1,50))**2 > 8)
print("Single well, curvature separation and unit-distance change passed.")

# Strict bracket for the spacing. All decimal endpoints here are rational.
def phase(y):
    z=y/(2+y)
    n=16
    v=4*sum(z**(2*j+1)/(2*j+1) for j in range(n))
    return v, v+4*z**(2*n+1)/((2*n+1)*(1-z*z))

require(6+9*F(1,4*16)<7)
require(18**2*F(4,3)**3<28**2)
d=F(3,4)
require(-36*d**-12 + 63*d**-6 + 168*d**-3 < 0)
d=F(49,50)
require(d*d>F(24,25))
require(42*(d**-12-d**-6) < F(612,100))
for n,low,high,den in [(1,133,140,6),(3,270,320,32),(4,270,320,56)]:
    v,w=phase(n*d*d)
    require(F(low,100)<v<=w<F(high,100))
    require((1+n*d*d)**5<=den**2)
require(F(11,7)-F(133,100)<F(1,4))
require(1-F(1,4)**2/2>F(9,10))
require(F(22,7)-F(270,100)<F(45,100))
require(1-F(45,100)**2/2>F(89,100))
require(F(320,100)-F(314,100)==F(6,100))
require(F(5,4)*(2+F(9,10))-F(2,4)-F(3,100)>3)
require(F(5,2)-F(3,2)*F(6,100)+2*F(89,100)-F(3,100)>4)
require(6*F(24,25)*(F(3,6)+F(12,32)+F(16,56))>F(668,100))
print("At c=1, B_* <= B <= 2: 3/4 < spacing < 49/50.")

# Packing and the corrected pressure bound. 1/sqrt(2) < 5/7.
require(6+F(9,2) < 12)
require(F(1,2) < F(5,7)**2)
require(F(16,36)*11*25/(1-F(5,7)) < 500)
require(F(1,1000)*500 <= F(1,2))
require((F(5,6)-F(1,2))/2 == F(1,6))
require(5*F(1,6)/2 == F(5,12))
require(F(1,1000)/F(1,10**120) == 10**117)
print("Pressure-corrected sufficient interval includes [0, 1/1000].")

# Only 3 < pi < 22/7 is used, sine values at half-integers are exact.
def core(t):
    return t**5/120 - t**2/8
require(core(F(3,2))+F(7,22)>0)
require(core(F(5,2))-F(7,22)<0)
require(4+F(22,7)**2 < 16)
require(5*(1-F(1,3)) > 1)
print("Softened example: two interior sign reversals certified.")

# Test the two derivations of the prefix lemma on rational step data.
# x=t^k, H(x)=x*rho(x), rho nonincreasing, Q decreasing.
# Do not silently replace a signed increment by its positive part.
def prefixes(x,rho,Q):
    H = [u*v for u,v in zip(x,rho)]
    S = [F(0)]
    T = [F(0)]
    for j in range(1,len(x)):
        S.append(S[-1]+Q[j-1]*(H[j]-H[j-1]))
        T.append(T[-1]+Q[j-1]*(x[j]-x[j-1]))
    return S,T,H

cases = signed = 0
for k in (1,2,5,11):
    x=[F(i,8)**k for i in range(9)]
    for i in range(9):
        for mask in range(256):
            Q=[F(2**(8-j)) if i==0 else F(1,i+j) for j in range(8)]
            rho=[F(1)]
            for j in range(8):
                rho.append(rho[-1]/(32 if (mask>>j)&1 else 1))
            S,T,H=prefixes(x,rho,Q)
            m=S[-1]/T[-1]
            if any(u>v for u,v in zip(H,H[1:])):
                signed+=1
            for j in range(1,9):
                require(S[j]>=m*T[j])
                require(S[j]>=rho[j]*T[j])
                if j>=2:
                    require(S[j-1]*T[j]>=S[j]*T[j-1])
            cases+=1
require(signed>0)
# Countertest if one removed the integrated order hypothesis.
S,T,_ = prefixes([0,1,2],[0,0,1],[2,1])
require(S[1]*T[-1]<S[-1]*T[1])
# Increasing Q can also fail even with decreasing primitive ratio.
S,T,_ = prefixes([0,1,2,3],[2,2,1,1],[1,4,5])
require(S[2]*T[-1]<S[-1]*T[2])
print("Rational prefix tests:",cases,"including signed increments:",signed)
print("Both deliberate violations failed the intended prefix inequality.")
print("PASS. These finite checks supplement the analytic argument.")
