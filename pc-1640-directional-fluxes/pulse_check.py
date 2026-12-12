"""Numerical checks of (18), (20) and the small-cutoff laws in colored.md.
Direct integration in time and starting phase, then a sideband sum.
"""
import numpy as np
from math import pi,cos,log
if not __debug__: raise SystemExit("Enable assertions")
b=.5
Delta=pi/b
z=2*pi*np.arange(256)/256
# Smooth pulse, integral one, supported inside (.05,.35).
r=np.linspace(-1,1,202)[1:-1]
h=.2+.15*r
w=np.exp(-1/(1-r*r))
w/=sum(w)
def transform(u):
    return np.exp(1j*u[...,None]*h) @ w

for sign,A,Aother in [(1,1.1,1.),(-1,1.,1.1)]:
    lam=.6
    def psi(t):
        # At viscosity zero cos(delta_s)=-s.
        return lam*Aother*(-sign)*np.cos(t)/(2*sign*b)
    def direct(y,triple):
        shifts=[(0,1.)]
        if triple: shifts+=[(Delta,-2*cos(Delta*A)),(2*Delta,1.)]
        B=0
        for shift,f in shifts:
            t=h+shift
            B+=f*(np.exp(1j*(A*np.sin(y)*t-psi(z[:,None]-2*sign*b*t))) @ w)
        return np.mean(abs(B)**2)
    q=abs(np.fft.fft(np.exp(-1j*psi(z)))/len(z))**2
    modes=np.arange(-13,14)
    assert abs(sum(q[modes])-1)<1e-13
    def weight(y,triple):
        yy=np.atleast_1d(y)
        u=A*np.sin(yy[:,None])-2*sign*b*modes
        t=transform(u)
        if triple: t=t*2*(np.cos(Delta*u)-np.cos(Delta*A))
        return abs(t)**2 @ q[modes]
    ys=[0,.23,.5,pi/2,2.4,4.,3*pi/2]
    for triple in (False,True):
        err=max(abs(weight(y,triple)[0]-direct(y,triple)) for y in ys)
        assert err<1e-12
        c=weight([pi/2,3*pi/2],triple)
        if triple: assert max(c)<1e-25
        else: assert min(c)>.5
        # Each critical point has two symmetric sides up to pi/2.
        # Integrate using distance exp(t) from a critical point.
        grid=np.linspace(-80,np.log(pi/2),4801)
        step=grid[1]-grid[0]
        dist=np.exp((grid[1:]+grid[:-1])/2)
        v=np.sin(dist)
        amp=(weight(pi/2-dist,triple)+weight(3*pi/2-dist,triple))*dist*step/pi
        coeff=2/3*sum(amp/v) if triple else 2/(3*pi)*sum(c)
        ratios=[]
        for x in (1e-1,1e-2,1e-4,1e-7):
            loss=-amp @ np.expm1(-2*x**3/(3*v))
            ratios.append(loss/(coeff*x**3*(1 if triple else log(1/x**3))))
        assert coeff>0 and abs(ratios[-1]-1)<.06
        print("sign %+d triple %s time/spectrum difference %.3g coefficient %.7g ratios"%(sign,triple,err,coeff),*(round(q,6) for q in ratios))
print("Pulse cross-checks passed for two incident fields.")
