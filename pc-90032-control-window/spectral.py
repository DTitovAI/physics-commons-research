"""Compare the two-image contours with the original Fourier sums.
This is a finite numerical diagnostic, not a proof of a tail bound.
"""
from flint import arb,ctx
import numpy as np
from fractions import Fraction as F

def require(ok):
    if not ok: raise ArithmeticError('check failed')
# Cauchy inverse and sign pattern with exact rational nodes.
for n in range(1,14):
    r=[F(5,7)+F(3,11)*j*j for j in range(1,n+1)]
    D=[]
    for i,x in enumerate(r):
        t=2*x
        for j,y in enumerate(r):
            if i!=j: t*=(y+x)/(y-x)
        D.append(t)
    for i,x in enumerate(r):
        for j,y in enumerate(r):
            require(D[i]*sum(t/((x+z)*(y+z)) for z,t in zip(r,D))==int(i==j))
print('Exact Cauchy inverse through size 13 passed')

ctx.prec=1260
delta=arb(2)/25
eps=delta**3
pairs=[]
for j in range(1,931):
    p=j*arb.pi()
    h=(p**2+1/(2*eps**2)).sqrt()
    r=1/(4*eps)+eps*p**2
    pairs.append((p,(-1)**(j+1)*(2*p/h)*h.sinh()*(-2*r).exp(),r))
def modes(v,x):
    t=delta**2*v
    a=delta**2*x
    f=0
    q=0
    for p,D,r in pairs:
        y=D*(-r*t).exp()
        f+=y*(p*a).sin()
        q+=y*p
    f=f*delta**2*(-a/(2*eps)).exp()
    q=q*eps*delta**2
    require(f.rad()<arb('1e-24') and q.rad()<arb('1e-24'))
    return float(f),float(q)
z,g=np.polynomial.legendre.leggauss(460)
p=6*z-.5j
d=float(delta)
r=.5j+d*p
h=np.sqrt(.5+r*r)
def integral(v,x):
    y=6*g/(2*np.pi)*r/(1j*h)*np.exp((h+1j*r-(2+d*d*v)*(r*r+.25))/d**3)
    return ((np.exp(-1j*p*x)-np.exp((1j*p-1/d)*x))@y,(1-2j*d*p)@y)
count=0
err=0
for i in [-3,-1,0,1,3]:
    for j in [F(1,30),F(2,5),F(1),F(3)]:
        exact=modes(arb(i),arb(j.numerator)/j.denominator)
        pair=integral(i,float(j))
        err=max(err,*[abs(x-y) for x,y in zip(exact,pair)])
        count+=1
require(err<1.e-10)
print('Original spectral sums at delta=0.08, %d pairs passed'%count)
print('Maximum discrepancy below 1e-10')
