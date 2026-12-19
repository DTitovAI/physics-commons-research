"""Deterministic finite diagnostics for the coil argument. Requires NumPy."""
import numpy as np
from math import pi,log
def small(x,tol=5e-10):
    assert np.max(np.abs(x)) < tol
rng = np.random.default_rng(3621)
for N in [33,67,101]:
    M = N//2
    indices = np.arange(N)
    theta = 2*pi*np.fft.fftfreq(N)
    lam = log(N)
    d = .39
    rho = .24
    u = .017
    X = rng.uniform(-1.,1.,N)
    # Filter implemented in the Fourier basis, with no Taylor truncation.
    m = pi-2*pi*rho/lam
    cut = np.clip((pi-np.abs(theta))/(pi-m),0.,1.)
    b = np.where(abs(theta)<=m,theta,np.sign(theta)*m*cut)
    ratio = np.ones_like(theta)
    np.divide(b,theta,out=ratio,where=theta!=0)
    V = np.exp(-1j*np.outer(theta,indices))
    shifts = np.outer(theta,u*X)
    shifted = np.exp(-1j*shifts)*V
    filt = (np.cos(shifts)-1j*ratio[:,None]*np.sin(shifts))*V
    mat = np.fft.ifft(filt,axis=0)
    small(mat.imag)
    # Include every free mode with a random coefficient.
    keep = abs(np.fft.fftfreq(N)*N) <= np.floor(N/2-d*N/lam)
    fc = np.fft.fft(rng.normal(size=N))*(~keep)
    f = np.fft.ifft(fc).real
    w = np.linalg.solve(mat.real,1.+u*f)
    moments = shifted @ w/N
    target = (theta==0).astype(float)
    small((moments-target)[keep])
    small(np.sum(w)-N)
    # Fourier antiperiodicity and the orientation in (7).
    nu = (theta[~keep]/(2*pi)-np.sign(theta[~keep])*.5)*lam
    assert max(abs(nu)) < d
    mod = np.exp(2j*pi*np.outer(indices/lam,nu)) @ fc[~keep]/N
    small(mod-(-1.)**indices*f)
    D = np.fft.ifft(1j*b)
    approx = w-u*np.fft.ifft(1j*b*np.fft.fft(X*w)).real
    assert np.max(np.abs(approx-1.-u*f)) < 12*u*u
    # Independently periodize the real-line kernel over 4001 images.
    hs = indices[:,None]+N*np.arange(-2000,2001)[None,:]
    grid = np.zeros_like(hs,dtype=float)
    np.divide((-1.)**hs*np.sinc(2*rho*hs/lam),hs,out=grid,where=hs!=0)
    tail_bound = lam/(pi*rho*N*N*1998)
    small(D-np.sum(grid,axis=1),tail_bound)
    print('Filtered matrix, moment and kernel checks passed for N =',N)

# Local alternating mass term. At odd N use a highest pair of grid modes.
for N in [20001,80001,320001]:
    h = np.arange(1,601)
    w0minus1 = -.25
    local = 2*w0minus1*np.sum((-1.)**h*np.cos(pi*h/N)/h)
    assert abs(local+2*log(2)*w0minus1) < .001
    assert local > 0.
print('Lower-trim correction sign and magnitude passed')

# Rounding to one of two parities at spacing 1/lam. An alternating
# bandlimited array has a gap, so a low-frequency correction cancels.
l = np.arange(-9000,9001)
p = np.sinc(l/24.)**4
p /= np.sum(p)
sign = (-1.)**l
x = .5*l+.217
freq = .44 # Fourier support of sinc^4 before modulation is [-1/12,1/12].
test = lambda v: np.sin(2*pi*freq*v+.88)
small(np.dot(sign*p,test(x)),1e-9)
for lam in [40.,110.,260.,1111.]:
    parity = (sign>0).astype(int)
    j = 2*np.rint((lam*x-parity)/2).astype(int)+parity
    assert np.all(sign*(-1.)**j==-1)
    assert np.max(abs(j/lam-x)) <= 1/lam+1e-10
    assert abs(np.dot(sign*p,test(j/lam))) < 2*pi*freq/lam+1e-9
print('Alternating gap and prescribed-parity rounding checks passed')

# Explicit endpoint bounds and triangle-wave witness.
assert 2*np.euler_gamma+2+.5*log(2.) < 3.51
assert .4*(pi*pi/3-1) < 1
assert 2*np.euler_gamma-4-2*log(5.)-96*log(2.)/(pi*pi) > -14
a = .25*np.sinc(l/4.)**2
tail = 8/(pi*pi*9000)
assert abs(1.-a.sum()) < tail
for r in [-.061,-.01,0,.05,.061]:
    small(np.dot(a*sign,np.exp(-2j*pi*r*4*l)),tail)
print('Explicit two-regime inequalities and gap-witness samples passed')
