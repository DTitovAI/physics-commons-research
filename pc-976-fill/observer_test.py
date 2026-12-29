"""Separate finite Fourier stress test with and without a Dirac kernel."""
import numpy as np
from math import exp, pi
def test(shift, scalar):
    # One Fourier sector in the second direction of a flat torus.
    # A finite matrix model of the boost congruence, no continuum inference.
    n=101
    wave=np.arange(-(n//2),n//2+1,dtype=float)+shift
    phase=np.exp(2j*pi*np.outer(np.arange(n)/n,wave))/np.sqrt(n)
    T=np.einsum('ji,i,ki->jk',phase,wave,phase.conj(),optimize=False)
    A=np.block([[-scalar*np.eye(n),T],[T,-scalar*np.eye(n)]])
    expected=sorted([q-scalar for q in wave]+[-q-scalar for q in wave])
    assert np.max(abs(np.linalg.eigvalsh(A)-expected))<1.e-8
    r=np.cos(2*pi*np.arange(n)/n)
    for L in (0,1,2,3,4):
        d=np.exp(np.r_[L*r/2,-L*r/2])
        eig=np.linalg.eigvalsh(A*d[:,None]*d[None,:])
        assert np.all(np.isfinite(eig))
        assert np.max(abs(eig[np.abs(expected)<1.e-10]),initial=0)<1.e-8
        for old,new in zip(expected,eig):
            if abs(old)<1.e-10: continue
            assert old*new>0
            assert exp(-L)-1.e-8<=new/old<=exp(L)+1.e-8
    print('Fourier slice',shift,scalar,'zero multiplicity',sum(abs(q)<1.e-10 for q in expected),'passed')
if __name__=='__main__':
    for data in [(0,0),(0.5,0),(0.5,0.5),(0,1.25),(0.5,-0.875)]:
        test(*data)
