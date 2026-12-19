"""Rational lower enclosures for the polar interpolation test. Python >=3.9."""
from fractions import Fraction as F
from math import factorial, isqrt

widths = [2]*22 + [3,3,3,4,5,6,7,8,10,12,14,16,19,23,27,32,
                    37,44,51,60,70,82,96,112,132,155,185,224]
assert len(widths)==50 and sum(widths)==1484
def atan_bounds(x):
    # 32 terms end with a negative term.
    lo = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(32))
    return lo, lo+x**65/65
a,b = atan_bounds(F(1,5))
c,d = atan_bounds(F(1,239))
P,Q = F(3141592653589793,10**15),F(3141592653589794,10**15)
assert P < 16*a-4*d <= 16*b-4*c < Q

def sincos(x,k):
    assert 0<x<F(13,10) and k in (0,1)
    part = sum((-1)**i*x**(2*i+k)/factorial(2*i+k) for i in range(10))
    return part,part+x**(20+k)/factorial(20+k)

def atanh2(t):
    # lower & upper log((1+t)/(1-t))
    assert 0<=t<=F(1,3)
    a = sum(2*t**(2*j+1)/(2*j+1) for j in range(14))
    return a, a+2*t**29/(29*(1-t*t))
l2,u2 = atanh2(F(1,3))
def loglow(x):
    n = 0
    assert x>0
    while x<1:
        x*=2
        n-=1
    while x>=2:
        x/=2
        n+=1
    # round down before taking powers
    t=(x-1)/(x+1)
    return atanh2(F(int(t*10**12),10**12))[0]+n*(l2 if n>=0 else u2)

def expminusupper(x):
    x=F(int(x*10**9),10**9)
    assert x>0
    return 1/sum(x**i/factorial(i) for i in range(40))

def gap(i,number):
    u,v = F(i-1,50), F(i,50)
    h = F(number,1000)
    s = sincos(v,1)[1]
    ratio = sincos(v+h,1)[0]/s
    assert ratio>1
    k = P+2*v
    j = k*sincos(v,0)[0]/s - v*v/15
    t = 2*u-Q/2
    bonus = t*t/2+t*h/2+h*h/6 if t>=0 else F(0)
    return k*loglow(ratio)+h*(loglow(h)-1-h*h/15+bonus)-expminusupper(j)

bounds=[gap(i,w) for i,w in enumerate(widths,1)]
assert min(bounds)>0
print("positive bands:",len(bounds),"sum of widths in thousandths:",sum(widths))
print("minimum certified gap exceeds",int(min(bounds)*10**7),"/ 10000000")
def rootlow(y):
    return F(isqrt(int(y*10**30)),10**15)
s3=rootlow(F(3))
x=(1+2/P)/s3
assert x<1 and sincos(1+F(max(widths),1000),1)[1] < (1+2/Q)/F(173205081,10**8)
assert F(173205081,10**8)**2>3
v=F(1,2)+2/Q**2*(P/2-F(1,2)-F(sum(widths),50000))
tail=2*rootlow(F(6))/(3*Q)*(1-x)*rootlow(1-x)
assert v+tail>F(7176,10000)
print("combined lower bound exceeds",int((v+tail)*10**7),"/ 10000000")
for L,reference in ((1,4),(3,14),(6,37),(10,91),(23,444),(24,469)):
    n=(L+1)//2
    D=2*L+1
    f=D-2*n+3
    count=sum(1+(D-m)//2 for m in range(f,D+1))
    assert count==n*(n-1)
    bound=int(L%2==0)+n*f+count
    assert bound==reference
    print("order",L,"upper budget",bound)
