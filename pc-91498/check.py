"""Exact inequalities for section 6, then optional-scale numerical diagnostics."""
if not __debug__: raise RuntimeError("Run without optimization, assertions are required.")
import cmath
import math
import random
from fractions import Fraction as F

def half_log(x):
    u=(x-1)/(x+1)
    assert 0<u<1
    n=28
    low=sum(u**(2*j+1)/(2*j+1) for j in range(n))
    return low,low+u**(2*n+1)/((2*n+1)*(1-u*u))

def exact():
    P,Q,eta=F(3,10),F(1,10),F(9,10)
    L,R=F(-2,5),F(1,2)
    for x in (L,R):
        assert P+Q+(P-Q)*x==2*x*x
    E,D=(1-R)/(1-L),(1+L)/(1+R)
    a,A=half_log(1/E)
    b,B=half_log(1/D)
    upper=2*eta*((1-R)*A*(1-D)-(1+L)*b*(1-E))/(1-E*D)
    lower=2*eta*((1-R)*a*(1-D)-(1+L)*B*(1-E))/(1-E*D)
    hi=(R-L)-(1-P)*a-(1-Q)*b
    lo=(R-L)-(1-P)*A-(1-Q)*B
    assert -F(47,1000)<lower<=upper<-F(46,1000)
    assert F(127,1000)<lo<=hi<F(128,1000)
    assert (1-eta**2)*hi**2/4<F(28,1000)**2
    print("Exact rational certificate: 0.046 < |delta h| < 0.047, required RHS < 0.028")

def mul(A,B):
    a,b,c,d=A
    e,f,g,h=B
    return (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)

def step(y,v,eta,t):
    z=cmath.sqrt(1-v*v+2j*y*eta*v)
    f=cmath.cosh(z*t)
    g=cmath.sinh(z*t)/z
    a=(eta+1j*y*v)*g
    b=math.sqrt(1-eta**2)*g
    return f+a,b,b,f-a

def diagnostic():
    rng=random.Random(91498)
    count=0
    for P,Q in ((.3,.1),(.02,.96),(.74,.74),(.61,.29)):
        h=(P-Q)/4
        d=math.sqrt(h*h+(P+Q)/2)
        L,R=h-d,h+d
        a=.5*math.log((1-L)/(1-R))
        b=.5*math.log((1+R)/(1+L))
        best=R-L-(1-P)*a-(1-Q)*b
        for n in (1,2,4,12,32):
            for i in range(30):
                times=[(a,b)[k%2]*rng.uniform(.001,2) for k in range(2*n)]
                if i==0: times[::2]=[1e-6]*n
                Y=[1,-1]*n
                x=0.
                for y,t in zip(Y,times):
                    x=y+(x-y)*math.exp(-2*t)
                x/=-math.expm1(-2*sum(times))
                x0=x
                val=0
                for y,t in zip(Y,times):
                    x1=y+(x-y)*math.exp(-2*t)
                    val+=((P if y==1 else Q)-1)*t+y*(x1-x)/2
                    x=x1
                assert abs(x-x0)<1e-12 and val<=n*best+1e-10
                for eta in (.05,.6,.9):
                    # Direct matrix-product exponent against the limiting scalar gain.
                    v=.001
                    W=(1,0,0,1)
                    for y,t in zip(Y,times):
                        W=mul(step(y,v,eta,t),W)
                    g=abs(cmath.acosh((W[0]+W[-1])/2).real)
                    scaled=(g-sum(times))/((1-eta**2)*v**2/2)
                    scaled+=P*sum(times[::2])+Q*sum(times[1::2])
                    assert abs(scaled-val)<.0001*n
                    count+=1
    print(count,"floating point comparisons with the scalar limit passed (diagnostic only)")

if __name__=='__main__':
    exact()
    diagnostic()
