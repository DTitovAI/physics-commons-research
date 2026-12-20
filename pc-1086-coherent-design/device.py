"""Solve the physical two-resonator resolvent separately from the polynomial formula."""
import numpy as np
from fractions import Fraction as F
assert __debug__
g=0.75
def scattering(x,t,site,a=0,b=0,dt=0):
    H=np.array([[-3j,1+1j*(t+dt)],[1-1j*(t+dt),-1j]])
    H[site,site]+=a-1j*b
    return 1-2j*g*np.linalg.inv(x*np.eye(2)-H)[0,0]
for t in (0.,0.01,.24,.77,1.55):
    s=t*t
    X=np.linspace(0.,5.,8001)
    for site in (0,1):
        peak=0. if site else np.sqrt(np.sqrt(9+10*s+s*s)-1)
        h=1.e-5
        def tang(x):
            return np.array([(scattering(x,t,site,*v)-scattering(x,t,site,*(-v)))/h for v in h*np.eye(3)])
        for x in (0.,peak,1.1,-2.,4.):
            D=tang(x)
            q=(x+2j)**2-s
            num=1+s if site else (x+1j)**2
            assert abs(scattering(x,t,site))<=1+1e-12
            assert np.max(np.abs(D+4j*g*np.array([num,-1j*num,2*t*(x+1j)])/q**2))<2e-8
        G=abs(tang(peak)[0])**2
        assert G>=max(abs(tang(x)[0])**2 for x in X[::16])-1e-8
    rows=[]
    for x in (0.,1.,-1.):
        v=np.array([(x+1j)**2,-1j*(x+1j)**2,2*t*(x+1j)])
        rows.extend([v.real,v.imag])
    assert np.linalg.matrix_rank(rows)==(2 if t==0 else 3)
    print('t',t,'two maxima and derivative tests passed')
def log_slope(u,site):
    return 2*site-4*F(4-u,(u+4)**2)
assert log_slope(2,0)==-F(2,9)
assert log_slope(0,1)==1
print('Exact logarithmic slopes in squared detuning: -2/9, 1.')
