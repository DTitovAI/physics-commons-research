"""Arithmetic controls. Finite examples illustrate the scale and do not certify a gap."""
from fractions import Fraction as F
from math import factorial, log, lgamma, exp

def log_enclosure(y,steps=72):
    # y is an integer >=1. Use log powers of 2 and the atanh series.
    def bounds(x):
        z=(x-1)/(x+1)
        lo=sum(2*z**(2*k+1)/(2*k+1) for k in range(steps))
        return lo,lo+2*z**(2*steps+1)/((2*steps+1)*(1-z*z))
    a=y.bit_length()-1
    b0,b1=bounds(F(2))
    t0,t1=bounds(F(y,2**a))
    return a*b0+t0,a*b1+t1

def coeff(j,r):return F((j+1)*10**(j+2*r),factorial(r)*factorial(j+r+1))
def series(j,R=100):
    v=sum(coeff(j,i) for i in range(R+1))
    rho=F(100,(R+2)*(j+R+3))
    return v,v+coeff(j,R+1)/(1-rho)
tail=F(20**81,factorial(81))*F(82,62)
assert 2*tail*3**20<1
e20lo=sum(F(20**j,factorial(j)) for j in range(81))
chi_lo=chi_hi=F(0)
for j in range(81):
    lo,hi=series(j)
    assert F(10**j,factorial(j))<=lo<=hi<3**100*F(10**j,factorial(j))
    chi_lo+=(j+1)*lo
    chi_hi+=(j+1)*hi
assert chi_lo<e20lo+tail and chi_hi+tail>e20lo
print('positive tail and 81 coefficient enclosures checked')
L60,H60=log_enclosure(60)
L4,H4=log_enclosure(4)
lo=-1-H60-F(5,6)*H4
hi=-1-L60-F(5,6)*L4
assert F('-6.249589864')<lo<hi<F('-6.249589863')
print('-6.249589864 < d_star < -6.249589863')
# Given the central label, each perpendicular cube contributes five other
# faces. Verify the optimal multinomial split for small labels by enumeration.
for m in range(1,41):
    q,r=divmod(m,4)
    opt=factorial(q+1)**r*factorial(q)**(4-r)
    assert min(factorial(a)*factorial(b)*factorial(c)*factorial(m-a-b-c)
       for a in range(m+1) for b in range(m-a+1) for c in range(m-a-b+1))==opt
print('40 split optimizations passed')
# For finite m compare the exact stated upper formula to a lower
# estimate using only the first term in each character coefficient.
def log_lower(m):
    a=[(m+i)//4 for i in range(4)]
    def k(j):return j*log(10)-lgamma(j+2)
    def c(j):return j*log(10)-lgamma(j+1)
    return -420+log(m+1)-sum(log(j+1) for j in a)+k(m)+sum(3*k(j)+2*c(j) for j in a)
def log_upper(m):
    t=m/40
    def G(x):return 100+log(1+10*x)+10*x
    return 121*(20+log(2))-m*log(4*t**6)+G(4*t)+20*G(t)+100*G(t**(5/6))
C=6+6*log(10)+5*log(4)
for m in (81,128,512,4096,10**6,10**9,10**12):
    h=-6*m*log(m)+C*m
    a=log_lower(m)
    b=log_upper(m)
    assert a<h<b
    print('m',m,'(lower-h)/m, (upper-h)/m',format((a-h)/m,'.7g'),format((b-h)/m,'.7g'))
# Normalized leading bracket in (16), ignoring rounding. For a fixed positive
# offset the approach can be slow. The limit proof is analytic.
for B in (100,1000,10000):
    A=exp(B) if B==100 else None
    dstar=-1-log(60)-5*log(4)/6
    for off in (-1,0,1):
        H=B-log(B)+dstar+off
        val=off+log(H/B)
        assert (val<0)==(off<=0)
        if A is not None:
            m=A/(6*H)
            assert abs((A-6*m*log(m)+C*m)/(6*m)-val)<1e-10
print('leading-bracket sign checks passed')
