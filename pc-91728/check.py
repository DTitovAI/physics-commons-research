"""Numerical diagnostics for (1) and (9), Python 3.10+, standard library.
Only the two signs and the constant enclosure use exact rational arithmetic.
"""
from fractions import Fraction as F
from math import exp, factorial, sqrt, fsum

def terms(n,x):
    u=(x/2)**n/factorial(n)
    for j in range(42):
        yield u
        u *= -(x/2)**2/((j+1)*(j+n+1))

def bessel(n,x):
    return fsum(terms(n,x))

def bracket(n,x):
    a=list(terms(n,x))
    # From j=2 onward these alternate with decreasing magnitudes for x<4.
    assert 0 < x < 4 and n in (0,1)
    return sorted([sum(a),sum(a[:-1])])

j0=F("3.8317059702075")
j1=F("3.8317059702076")
assert bracket(1,j0)[0]>0 and bracket(1,j1)[1]<0
# Integral representation gives |J0'| <= 1.
v0,v1=bracket(0,j0)
v0-=j1-j0
v1+=j1-j0
assert v0<v1<0
lo,hi=j0*j0*v1*v1/2,j1*j1*v0*v0/2
assert 1<lo<hi and hi-lo<F(1,10**11)
print("Rational J1 root bracket", str(j0), str(j1))
print("Outward C* interval in 1e-10 units", int(lo*10**10), -((-hi*10**10)//1))

j=float((j0+j1)/2)
V=j*j*bessel(0,j)**2/2
assert abs(V-fsum(i*bessel(i,j)**2 for i in range(1,42)))<2e-13
print("Bessel variance series",format(V,'.10f'))
for n in (3,5,9):
    x=n+.37
    direct=fsum(i*bessel(i,x)**2 for i in range(1,42))
    v=x*x*(bessel(0,x)**2+bessel(1,x)**2)/2-x*bessel(0,x)*bessel(1,x)/2
    assert abs(direct-v)<2e-11

# Direct finite-M evaluation. Expand det(I + D) with coefficient at (a,b)
# of I + D the Hermite compression of exp(i(a-b)*sigma*x) in variance-one
# coordinates. The constant is I. Diagonal phases i^n are removed.
# By the determinant identity this is E prod_l (1-z U_l)^-1 (1-w / U_l)^-1.
# This diagnostic does not use the limiting polynomial or the CLT.
def finite(M,k,v):
    def matrix(l):
        x=l*v/sqrt(M)
        return [[exp(-x*x/2)*sqrt(factorial(i)*factorial(h))*
                 fsum((-1)**(h-r)*x**(i+h-2*r)/
                      (factorial(i-r)*factorial(h-r)*factorial(r))
                      for r in range(min(i,h)+1))
                 for h in range(M)]for i in range(M)]
    Y={l:matrix(l) for l in range(-k,k+1)}
    steps=sorted(((a,b)for a in range(k+1) for b in range(k+1)
                  if a+b>0),key=sum)
    inv={(0,0):Y[0]}
    dz={}
    det={(0,0):1}
    for a,b in steps:
        W=[[0.]*M for _ in range(M)]
        t=0.
        for h,i in steps:
            if h>a or i>b:
                continue
            P=Y[h-i]
            Q=inv[a-h,b-i]
            for jcol,col in enumerate(zip(*Q)):
                for jrow,row in enumerate(P):
                    z=sum(x*y for x,y in zip(row,col))
                    W[jrow][jcol]-=z
                    if jrow==jcol:
                        t+=(h+i)*z
        inv[a,b]=W
        # Euler derivative of log determinant equals Tr[(I+D)^-1 Euler(D)].
        dz[a,b]=t
        det[a,b]=sum(det[a-h,b-i]*dz[h,i] for h,i in steps
                     if h<=a and i<=b)/(a+b)
    return [det[i,i] for i in range(k+1)]

A=bessel(1,2*j)/j
B=bessel(1,3*j)/(1.5*j)
assert A>0
shift=2*B/(3*A)
derivative=4*bessel(0,j)/j
print("Finite mode diagnostics (rounded). Third ratio near tuned first zero")
print("M  q1 at zero scale   q2/q1 there   tuned q3/q2")
for M in (6,12,24,36):
    _,q1,q2=finite(M,2,j/2)
    _,_,t2,t3=finite(M,3,j/2-shift/(M*derivative))
    print(M,*(format(x,'.6f')for x in (q1,q2/q1,t3/t2)))
    assert q2>q1>1 and t3>t2>0
