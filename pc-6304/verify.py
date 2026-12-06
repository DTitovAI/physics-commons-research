"""Numerical finite-torus tests of the KMS filter, free formula and mode conventions.
This is a finite-dimensional control only. No fitting of hydrodynamic parameters.
"""
import numpy as np
from scipy.integrate import quad

L = 6
beta = 1.37
mu = 0.29
theta = 0.37
hop = -np.exp(1j*theta)
I = np.eye(2**L)
def annihilator(x):
    c = np.zeros_like(I)
    for j in range(2**L):
        if (j>>x)&1:
            c[j^(1<<x),j] = (-1)**((j & ((1<<x)-1)).bit_count())
    return c
c = [annihilator(x) for x in range(L)]
n = np.array([a.T@a for a in c])
H0 = -mu*n.sum(0) + sum(hop*(c[(x+1)%L].T@c[x]) + hop.conjugate()*(c[x].T@c[(x+1)%L]) for x in range(L))
V = sum(n[x]@n[(x+1)%L] for x in range(L))
p = 2*np.pi*np.arange(L)/L
disp = -2*np.cos(p-theta)-mu
w = 0.5/np.cosh(beta*disp/2)
grid = [0.0,0.37,2.9,11.0]
def check(lam):
    E,R = np.linalg.eigh(H0+lam*V)
    rho = np.exp(-beta*(E-E[0]))
    rho /= rho.sum()
    dw = E[:,None]-E[None,:]
    modes = R.conj().T@n@R
    means = np.einsum('xii,i->x',modes,rho)
    A = modes-means[:,None,None]*I
    N = np.fft.fft(A,axis=0)/np.sqrt(L)
    Fweight = np.sqrt(rho[:,None]*rho[None,:])
    Sweight = (rho[:,None]+rho[None,:])/2
    assert np.max(abs(Sweight/np.cosh(beta*dw/2)-Fweight))<5e-14
    for t in grid:
        phase = np.exp(1j*t*dw)
        F = (A*A[0].conj()*Fweight*phase).sum(axis=(1,2))
        Fk = (abs(N)**2*Fweight*phase).sum(axis=(1,2))
        assert np.max(abs(F.imag))<1e-12
        assert np.max(abs(np.fft.fft(F)-Fk))<1e-12
        # A basis-independent test of the static conserved mode even at degeneracy.
        assert abs(Fk[0]-(abs(N[0])**2*rho[:,None]).sum())<1e-12
        if lam==0:
            exact = abs(np.fft.ifft(w*np.exp(-1j*disp*t)))**2
            assert np.max(abs(exact-F))<1e-12
            assert abs(F.sum()-np.mean(w*w))<1e-12
        # Independently integrate the time convolution for a complex Fourier mode.
        if t==0.37:
            coeff = abs(N[1])**2*Sweight
            def integrand(u):
                return (coeff*np.exp(1j*(t-u)*dw)).sum()/(beta*np.cosh(np.pi*u/beta))
            val = sum(factor*quad(lambda u: fun(integrand(u)),-15*beta,15*beta,
                                  epsabs=1e-13,epsrel=1e-12,limit=250)[0]
                      for fun,factor in [(np.real,1),(np.imag,1j)])
            assert abs(val-Fk[1])<1e-11
    return Fk[0].real

if __name__=='__main__':
    for lam in (0,0.02,0.15):
        print('lambda=%.2f   conserved T*chi=%.9f   mode and KMS checks passed'%(lam,check(lam)))
    print('Free two-sided Wick formula checked at all 6 sites at 4 times.')
    print('No thermodynamic or diffusive limit inferred from these controls.')
