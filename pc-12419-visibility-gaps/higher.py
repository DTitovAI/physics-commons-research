"""Rational constant tests and separate complex-sphere diagnostics for dimensions.md."""
from fractions import Fraction as F
import numpy as np
for d in range(2,51):
    h=sum(F(1,j) for j in range(1,d+1))
    z=(d-h)/(d-1)
    q=(z*F(d-1,d)**2)**(d-1)/d
    c=d*q**3/(128*(d+1)*d**8*(d-1)**3)
    assert F(1,2)<=z<1 and 0<c<z/d
    for k in (2,7,25,1300):
        r=q/(8*k*d**4*(d-1))
        assert 2*k*d**4*(d-1)*r==q/4
        assert 3*q*d*r*r/(4*(d-1)*(d+1))==F(3,2)*c/(k*k)
        assert d*r*r<d-1
        b=(z-c/(k*k))*F(d-1,d)
        assert b**(d-1)/d>=q
print('196 exact dimension/setting comparisons passed.')
rng=np.random.default_rng(3214)
def samples(n,d):
    u=rng.normal(size=(n,d))+1j*rng.normal(size=(n,d))
    return u/np.linalg.norm(u,axis=1)[:,None]
for d in (2,3,5,9):
    w=samples(50000,d)
    x=np.abs(w)**2
    expected=sum(1/i for i in range(1,d+1))/d
    assert abs(x.max(axis=1).mean()-expected)<.006
    A=np.linspace(-.4,.6,d)
    assert (np.abs(x @ A)<=.002).mean()<.004*(d-1)+.003
    b=.7
    assert abs(np.maximum(1-(1-x[:,0])/b,0).mean()-b**(d-1)/d)<.006
    wc=samples(len(w),d)
    v=wc-w*np.sum(w.conj()*wc,axis=1)[:,None]
    v/=np.linalg.norm(v,axis=1)[:,None]
    wp=np.sqrt(.96)*w+.2*v
    assert np.allclose(np.abs(np.sum(w.conj()*wp,axis=1))**2,.96)
    assert abs((np.abs(wp[:,0])**2).mean()-1/d)<.006
print('Haar coordinates, bands, cap integral and rotation diagnostics passed for dimensions 2,3,5,9.')
