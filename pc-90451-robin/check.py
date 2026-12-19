"""Illustrations of PC-90451. Numerical checks only.
Requires Python, NumPy, SciPy. No network access or external data.
"""
import numpy as np
from scipy.special import kve
from scipy.integrate import quad
assert __debug__
def beta(x):
    return 1+x*kve(0,x)/kve(1,x)

def f(x,r):
    return np.exp(-x*(r-1))*kve(1,r*x)/kve(1,x)

def disk_checks():
    xs=np.geomspace(1.e-9,1.e3,1120)
    b=beta(xs)
    a=b*b-b-1-xs*xs
    assert np.max(a)<-.5 and np.min(a)>=-1.000000002
    assert np.all(b[xs>2]-1>=xs[xs>2]-.5)
    small=xs[xs<2]
    assert np.all(small*kve(0,small)/kve(1,small)>=small**2/4)
    print('Bessel checks',len(xs))

def boundary(x,n,scale):
    # Real radial graph with no first mode, exact perimeter by dilation.
    # The radial test is orthogonal in the form by n-fold symmetry.
    t=2*np.pi*np.arange(4096)/4096
    amp=scale/n**2
    R=1+amp*np.cos(n*t)
    Rp=-n*amp*np.sin(n*t)
    length=np.mean(np.hypot(R,Rp))
    R/=length
    Rp/=length
    weight=np.hypot(R,Rp)
    assert abs(np.mean(weight)-1)<2.e-14
    b=beta(x)
    F=f(x,R)
    Fp=-(1/R+x*kve(0,x*R)/kve(1,x*R))*F
    flux=-R*Fp+1j*Rp*F/R-b*F*weight
    u=np.mean(F*flux).real
    h=amp/(2*length)
    if n==2:
        # Two real members of the circular doublet.
        value=u-abs(np.mean(F*flux*np.exp(2j*t)))
        div=h
    else:
        j=n+1
        tau=7/6 if x<2 else 0
        qv=(tau*h)**2*(j*(1+.5*np.mean((Rp/R)**2))+x*x*np.mean(R**2)/(2*n)-b)
        cross=tau*h*np.mean(flux*np.exp(-1j*n*t)).real
        value=u+2*cross+qv
        div=h*h
    # u0 has an additional angular-energy subtraction.
    sub=quad(lambda r:f(x,r)**2/r,1.02,1.12,epsabs=1.e-14)[0]
    assert R.max()<1.02 and u-sub<0
    assert value<0
    return u/div,value/div

def curved(rho,x):
    # Tangent phase s+psi closes by half-turn symmetry.
    n=32768
    t=2*np.pi*np.arange(n)/n
    z=1-rho*np.exp(2j*t)
    k=(1-rho*rho)/abs(z)**2
    psi=-np.angle(z)
    freq=np.fft.fftfreq(n,1/n)
    freq[0]=1
    H=np.fft.ifft(np.fft.fft(psi)/(1j*freq)).real
    H-=np.mean(H)
    amp=1+H
    D=np.mean(psi**2)
    assert abs(np.mean(k)-1)<1.e-10
    assert abs(np.mean(k*psi**2)-D)<1.e-10
    assert abs(np.mean(np.exp(1j*(t+psi))))<1.e-12
    def terms(y):
        r=1+y/x
        w=1+(r-1)*k
        d=1/r+x*kve(0,x*r)/kve(1,x*r)
        G=f(x,r)**2/x
        direct=np.mean((w*(d*d+x*x+psi**2/r**4+1/r**2))*amp**2+psi**2/w)
        reduced=np.mean(w*amp**2*psi**2/r**4+psi**2/w-2*d*amp*psi**2/r)
        return G*direct,G*reduced
    # Independent integrations of the original positive bulk and reduced form.
    left=quad(lambda y:terms(y)[0],0,40,epsabs=2.e-12)[0]-beta(x)*np.mean(amp**2)
    right=quad(lambda y:terms(y)[1],0,40,epsabs=2.e-12)[0]
    assert abs(left-right)<5.e-9 and right<0
    print('curvature max %.3f, x %g, phase trial Q/D %.8g, mismatch < 5e-9'%(max(k),x,right/D))

if __name__=='__main__':
    disk_checks()
    for n in (2,3,4,7,13):
        rows=[boundary(x,n,.065) for x in (1.e-7,.001,.4,1.8,2,7)]
        print('mode %2d, maximum scaled corrected/split value %.8g'%(n,max(b for a,b in rows)))
        if n==3:
            assert rows[0][0]>0
            print('control at x=1e-7, base %.8g, corrected %.8g'%rows[0])
    for r in (.45,.95,.995):
        curved(r,60)
    print('PASS on sampled tests only')

