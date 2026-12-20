"""Quadrature and finite-symmetry tests for the order estimates."""
import numpy as np
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from math import cos, sin, pi, sqrt, exp

def upper(c,h,n):
    # h is x_z; t in [0,1]. Condition on signs and transverse azimuth.
    a,b=leggauss(n); low,high=2*c,1-2*c
    T=np.r_[low*(a+1)/2,low+high*(a+1)/2]
    W=np.r_[low*b/2,high*b/2]
    angles=(np.arange(2*n)+.5)*pi/n
    S=np.repeat([-1.,1.],2*n)
    u=h*S; v=sqrt(1-h*h)*np.tile(np.cos(angles),2)
    root=lambda t:np.sqrt(np.maximum(0.,1-t*t))
    def score(t):
        return t+c*(1-t)*(u*t+v*root(t))
    # Exact primitive of the tilted proposal, inversion by bisection.
    def cdf(l):
        lo=np.zeros((len(l),len(u))); hi=lo+1
        for _ in range(50):
            t=(lo+hi)/2; mask=score(t)<l[:,None]
            lo[mask]=t[mask];hi[~mask]=t[~mask]
        t=(lo+hi)/2
        return np.mean(t+c*(u*t*t+v*(np.arcsin(t)+t*root(t)))/2,axis=1)
    grid=np.r_[np.linspace(-c,2*c,161),np.linspace(2*c,1,321)[1:]]
    F=cdf(grid)
    assert np.all(np.diff(F)>-1e-11)
    assert np.max(abs(F[grid>=c]-grid[grid>=c]))<=5*c*c+1.e-11
    t=T[:,None]
    z=u*t+v*root(t)
    w=2*(1+c*z)*np.interp(score(t),grid,F)
    dot=sqrt(1-c*c)*(S*t-h*z)+h*z
    err=0.
    for a in [-1,1]:
        err+=W@np.mean(abs(w*(S==a)-2*np.maximum(0,c*z+a*dot)),axis=1)/2
    assert abs(W@w.mean(axis=1)-1)<.01*c*c+1e-7
    return err/c**2
for c in [.1,.05,.025,.0125]:
    vals=[upper(c,h,36) for h in [0,.35,.8,1]]
    assert max(vals)<24
    print("c",c,"upper diagnostic, pre-readout TV/c^2",*[round(float(q),4) for q in vals])

# Separate exactly transformable case of (4): rho(t)=t exp(-t^2/2),
# A=cos^2(phi), so D=(1-q_1^2)exp(-|q|^2/2)/(2 sqrt(2 pi)).
# Integrate out the perpendicular coordinate of q first.
for phi in [0,.2,pi/4,pi/2,2.4]:
    for t in [-3,-1,0,.17,1.,4]:
        def g(u):
            return (1-u*u*cos(phi)**2-sin(phi)**2)*exp(-u*u/2)/2
        direct=quad(g,-t,np.inf,epsabs=1e-12)[0]-quad(g,-np.inf,-t,epsabs=1e-12)[0]
        assert abs(direct-t*exp(-t*t/2)*cos(phi)**2)<1.e-10
print("30 signed-query normalization tests passed")
# At fixed q-radius and uniform n, a uniform tangent azimuth gives
# projection uniform on [-M,M]. Quantify the offset replacement error.
for ell in [.1,.01,.001,1e-4]:
    I=quad(lambda x:x/(1+x)**4*(1-1/sqrt(1+(ell*x)**2)),0,1/ell,epsabs=1e-14)[0]
    I+=quad(lambda y:ell**2*y/(ell+y)**4*(1-1/sqrt(1+y*y)),1,np.inf,epsabs=1e-14)[0]
    assert I<=ell**2*(1+np.log(1/ell))
    print("width",ell,"radial cost / bound",round(I/(ell**2*(1+np.log(1/ell))),6))
