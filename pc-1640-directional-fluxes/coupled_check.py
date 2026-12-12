"""Independent time-domain checks for the unequal-diffusivity construction.
Only NumPy is required. The integrator omits the stationary tail and supplies
no error certificate. This is a sensitivity test for coupled.md, §§2–4.
"""
from math import ceil, sqrt, pi
import numpy as np
if not __debug__: raise SystemExit('Enable assertions')
norm=np.linalg.norm
b=.5
s=np.array([1.,-1.])
F=np.array([1.,1.1])
gamma=np.array([.71,-.33])
t0=.28
def run(scale,lam,sign,refine=1):
    nu=scale**-3
    D=nu*(1-lam**2)
    C=np.hypot(2*b,D)
    A=F/C
    delta=np.arctan2(D,-2*s*b)
    i=0 if sign==1 else 1
    j=1-i
    ell=(A[j]/nu)**(1/3)
    omega=nu*ell**2
    age=1.25/omega
    N=4*scale
    n=np.arange(-N,N+1)
    diag=nu*(1+n*n)
    drift=1j*b*s[:,None]*n[None,:]
    def coeff(t):
        Z=A*np.exp(1j*(delta+gamma[::-1]-s*b*t))/(2j)
        u=Z-lam*Z[::-1]
        du=(-1j*s*b*Z)-lam*(-1j*s*b*Z)[::-1]
        # Horizontal MHD evaluated at the positive harmonic.
        assert max(abs(du-1j*s*b*u+nu*(u+lam*u[::-1])-F*.5*np.exp(1j*(gamma[::-1]-s*b*t))))<1e-12
        return u
    def rhs(t,y):
        u=coeff(t)[::-1,None]
        z=y+lam*y[::-1]
        rate=2*np.vdot(y,diag*z).real
        r=drift*y-diag*z
        r[:,1:]-=1j*u*y[:,:-1]
        r[:,:-1]-=1j*np.conj(u)*y[:,1:]
        return r,rate
    count=ceil(age*(b*N+2+max(diag)*2)/.36)*refine
    step=age/count
    y=np.zeros((2,len(n)),complex)
    y[i,N]=1
    total=0.
    for k in range(count):
        t=t0+k*step
        q,f=rhs(t,y)
        v,g=rhs(t+step/2,y+step*q/2)
        w,h=rhs(t+step/2,y+step*v/2)
        z,l=rhs(t+step,y+step*w)
        y+=step/6*(q+2*v+2*w+z)
        total+=step/6*(f+2*g+2*h+l)
    defect=abs(norm(y)**2+total-1)
    assert 0<total<1 and defect<5e-6
    if lam: assert norm(y[j])>1e-8
    else: assert norm(y[j])<1e-15
    # Evaluate phase correction in physical coordinates, then project.
    size=128*scale
    grid=np.arange(size)*(2*pi/size)
    modes=np.fft.fftfreq(size,1/size)
    def trial(t,correct):
        r=omega*(t-t0)
        theta=grid+sign*b*t+gamma[i]+delta[j]
        q=grid-sign*b*t+gamma[j]
        p=grid+sign*b*(t-t0)-sign*b*t0+gamma[j]
        phase=lam*A[i]/(2*sign*b)*(np.cos(q+delta[i])-np.cos(p+delta[i]))
        w0=np.exp(1j*(phase-ell*r*np.sin(theta))-r**3*np.cos(theta)**2/3)
        a=np.fft.fft(w0)/size
        out=np.zeros_like(y)
        out[i]=a[n]
        if correct:
            out[j]=lam*nu/(2*sign*b)*1j*modes[n]*out[i]
        return out
    t=t0+age
    dt=1e-4
    def defect_vec(correct):
        derivative=(trial(t+dt,correct)-trial(t-dt,correct))/(2*dt)
        return derivative-rhs(t,trial(t,correct))[0]
    raw=norm(defect_vec(False)[j])
    corrected=norm(defect_vec(True)[j])
    error=norm(trial(t,True)-y)
    print("scale %2d lambda %+.2f sign %+d steps %5d error %.6g opposite %.5g energy defect %.3g residual %.4g -> %.4g"%
           (scale,lam,sign,count,error,norm(y[j]),defect,raw,corrected))
    return error,corrected,raw,y

for lam,sign in ((.6,1),(-.6,-1),(.6,-1),(0.,1)):
    results=[run(scale,lam,sign) for scale in (6,12,24)]
    a,b1,c=results
    assert c[0]<b1[0]<a[0]
    if lam:
        assert c[1]<.35*c[2] and c[1]/c[2]<a[1]/a[2]
    fine=run(12,lam,sign,2)
    print("same cutoff, half-step difference %.5g"%norm(b1[-1]-fine[-1]))
    assert norm(b1[-1]-fine[-1])<1e-5
print("Time-domain checks passed. No inference on the infinite-age limit from finite runs.")
