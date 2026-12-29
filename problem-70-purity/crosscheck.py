"""Independent exact check via grid intervals, determinant tests and rational squares.
No imports from the adaptive certificate. Rounds against the estimate.
"""
from fractions import Fraction as F
from math import isqrt
if not __debug__: raise RuntimeError("enable assertions")
M=10**7
D=F(1,50)
def floor_root(t):
    s=F(isqrt((t.numerator*M*M)//t.denominator),M)
    assert s*s<=t<(s+F(1,M))**2
    return s
def ceil_root(t):
    return floor_root(t)+F(1,M)
def tile(i):
    l,r=F(i,10000),F(i+1,10000)
    m=D/l
    # Maximise sqrt(p(1-p-t)) + t/2 over t in [0,m].
    if 2*r+m<=1:b=ceil_root(r*(1-r-m))+m/2
    elif 2*l>=1:b=ceil_root(l*(1-l))
    else:b=F(1,2)
    z=min(l-l*l,r-r*r)-D/2
    # For a>=b_small the smallest possible a solves
    # a^2+(b-a)^2=z on the right half of [0,b].
    assert 2*z>b*b
    a=(b+floor_root(2*z-b*b))/2
    assert 2*a>b and a*a+(b-a)**2<=z
    w=a*a/r
    x=ceil_root(w/l)
    assert m*x<=w and w<=1-l<=2*w
    # Upper bound the quadratic at 0 and m and at the stationary point if needed.
    assert w<=1-r or w<=1-l
    t=2*x*(1-l-w)-l
    u=max(F(0),x*x-2*x)
    delta=(D+max(F(0),m*(t+m*u)))/(2*w-m*x)
    c=1-r-m-delta
    P=r+D/(2*l)
    # Seek an admissible lower eigenvalue by bisection on the determinant.
    s=max(l,c)
    e=F(1)
    for _ in range(13):
        t=(s+e)/2
        if (t-c)*(t-l)<a*a:s=t
        else:e=t
    assert (s-l)*(s-c)<=a*a and s>=F(65,100)
    t=s*s-P*P/(s*s)
    k=F(38,1000)
    v=(1-s*s)/2
    assert t>=F(48,100)**2 and t-v-k*k>0 and (t-v-k*k)**2>=4*k*k*v
for i in range(1100,8000):tile(i)
print("6900 closed grid cells checked via the determinant and squared inequalities.")
