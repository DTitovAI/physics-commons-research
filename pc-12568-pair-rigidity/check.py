"""Reproducible floating-point cross-checks. No infinite-volume claim rests on these."""
import numpy as np

pi = np.pi
def quad(n, end):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x+1)*end/2, w*end/2

def radial(r):
    return np.exp(-(r*r+1/(r*r))**2)

def density_constants():
    r, w = quad(128, 3.)
    norm = 2*pi*(w @ radial(r))
    t, v = quad(256, 3.)
    assert abs(norm-2*pi*(v @ radial(t))) < 2e-12
    # Independent Abel calculation with z=t+s^2 and even w variable.
    s, ds = quad(90, 3.)
    err = 0.
    for a in (2., 2.1, 2.7, 3.5, 4.):
        z = a+s[None,:]**2+s[:,None]**2
        abel = 8/pi * ds @ (z*np.exp(-z*z)) @ ds
        err = max(err, abs(abel/np.exp(-a*a)-1))
    assert err < 2e-11
    print("column normalizer c %.12f; Abel max relative residual %.3g" % (1/norm, err))
    return 1/norm

def profile(r, c, radius):
    j2 = np.arange(-radius,radius+1)**2
    u, count = np.unique(j2[:,None]+j2,return_counts=True)
    y = r[:,None]/np.sqrt(u[1:])
    return c*(radial(y)/y) @ (count[1:]/u[1:])

def plane():
    c = density_constants()
    k = np.array([.04,.16,.4,.62,.8,1.,1.4,2.,3.,7.])
    g = profile(k,c,45)
    print("r, g(r) rounded (incl. underflow)", list(zip(k.tolist(),g.round(10).tolist())))
    assert g.min() >= 0 and g.max()>1.05
    # Integrate the Fourier transform of g-1 with an angular trapezoid.
    # Do not use self-duality to evaluate this transform.
    for end in (12.,18.):
        r = np.arange(1,int(end*420)+1)/420
        h = profile(r,c,55)-1
        assert max(abs(h-profile(r,c,65)+1))<2e-13
        ang = np.cos(2*pi*np.arange(1024)/1024)
        out = []
        for freq in k:
            b = np.cos((2*pi*freq*r[:,None])*ang).mean(axis=1)
            # Endpoint correction at zero, (r h(r) J0)'(0) = -1.
            trap = ((r*h) @ b-end*h[-1]*b[-1]/2)/420
            out.append(1+2*pi*(trap-1/(12*420**2)))
        error = max(abs(g-out))
        print("Hankel cutoff %g; tail |h| %.3g; max absolute residual %.3g" %
              (end, abs(h[-1]), error))
        assert error < (1e-5 if end==12 else 4e-7)

def line():
    # Finite periodic analogue of the smooth cutoff equation.
    n = 401
    k = np.fft.fftfreq(n)
    t = np.clip((np.abs(k)-.075)/.115,0,1)
    bump = lambda y: np.exp(-1/np.maximum(y, 1e-8))
    chi = bump(1-t)/(bump(t)+bump(1-t))
    u = np.random.default_rng(12568).uniform(-.035,.035,n)
    pu = np.fft.ifft((1-chi)*np.fft.fft(u)).real
    band = k[(k>0)&(k<.075)]
    def gap(y):
        phases = band[:,None]*(np.arange(n)+y)
        return np.max(abs(np.exp(-2j*pi*phases).mean(axis=1)))
    x = pu
    before = gap(x)
    for _ in range(16):
        coeff = np.ones(n,complex)
        acc = np.zeros(n,complex)
        for q in range(2,16):
            coeff *= (-2j*pi*k)/q
            acc += coeff*np.fft.fft(x**q)
        new = pu-np.fft.ifft(chi*acc).real
        diff = max(abs(new-x))
        x = new
    after = gap(x)
    print("gap amplitudes linear %.6g, nonlinear %.6g; step %.3g" % (before,after,diff))
    assert before>1e-8 and after<1e-12 and diff<1e-13 and max(abs(x))<.125
    p = np.fft.ifft(1-chi).real
    block = p[(np.arange(6)[:,None]-np.arange(6))%n]
    mineig = np.linalg.eigvalsh(block)[0]
    print("linear six-coordinate block least eigenvalue %.8f" % mineig)
    assert mineig>0 and np.min(p[0]-p[1:])>0

if __name__=='__main__':
    plane()
    line()
    print('PASS: illustrative finite checks only')
