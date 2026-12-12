"""Local consistency tests. No pair of exact equilibria is assumed."""
import numpy as np
from fractions import Fraction as F
from math import pi

def angular():
    # Direct kernel on symmetric double sectors 2h < r < 1.
    # Use log radius and a periodic trigonometric angular quadrature on each wedge.
    nodes,weights=np.polynomial.legendre.leggauss(72)
    errs=[]
    for alpha in (pi/12,pi/6,pi/4,pi/3,5*pi/12):
        theta=np.r_[alpha*nodes,pi+alpha*nodes]
        v=np.tile(alpha*weights,2)
        assert abs(np.cos(2*theta)@v-2*np.sin(2*alpha))<2e-13
        # Evaluate the horizontal gradient by summing opposite rays analytically.
        # Pairing eliminates the odd O(1/r) term before floating point evaluation.
        for L in (6,10,20,40,80):
            J=L-np.log(2.)
            t=(np.log(2.)+J*(1+nodes)/2)[:,None]
            z=np.exp(-2*t)
            co=np.cos(2*alpha*nodes)
            paired=(co-z)/(1-2*z*co+z*z)
            kernel=weights@(paired@(alpha*weights))*J/(2*pi)
            asym=L*np.sin(2*alpha)/pi
            errs.append(abs(kernel-asym))
            assert abs(kernel-asym)<0.7
            if L==80 and alpha==pi/4:
                assert abs(kernel/L-1/pi)<0.004
                assert abs(kernel/L-1/(2*pi))>0.12
    print('25 sector-gradient controls, largest remainder divided by h',round(max(errs),7))
    rng=np.random.default_rng(738)
    c=np.cos(2*np.pi*(np.arange(1024)+.5)/512)
    for i in range(500):
        f=rng.integers(0,2,len(c))
        diff=np.abs(f-(c>0))
        assert abs((np.maximum(c,0)-c*f).sum()-np.abs(c)@diff)<5e-12
    print('500 angular deficit identities, incorrect half-coefficient rejected')

def exact():
    # Angular operator on quadratic modes, unit-disk Weiss energy divided by pi.
    for j in range(1,100):
        w=F(j,200)
        for q in [0,2*w,1]:
            a=F(0) if q!=1 else (1-2*w)/4
            b=(q-2*w)/2-a
            f=q-2*w
            assert 2*a+2*b==f
            grad=a*a+b*b
            source=2*f*(a+b)/4
            boundary=2*(3*(a*a+b*b)+2*a*b)/4
            assert grad+source-boundary==f*(a+b)/4
            if q==0:
                assert f*(a+b)/4==w*w/2>0
            if q==2*w:
                assert a==b==0
            if q==1:
                assert a+b>0
    print('297 exact quadratic controls including separation of the two flat cases')

if __name__=='__main__':
    assert __debug__
    angular()
    exact()
