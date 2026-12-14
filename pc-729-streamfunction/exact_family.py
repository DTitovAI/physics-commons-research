"""Nontrivial, exact steady families. Diagnostics use floating quadrature."""
import math
import numpy as np
from numpy.polynomial.legendre import leggauss


def solve(waves, amp, drift, delta, a, nx, order):
    k = waves * 2 * math.pi
    theta = 2 * math.pi * np.arange(nx)[None, :] / nx
    c, s = np.cos(theta), np.sin(theta)
    frequencies = np.fft.fftfreq(nx, 1 / nx) * k
    inv = np.zeros(nx, dtype=complex)
    inv[1:] = 1 / (1j * frequencies[1:])
    inv[nx//2] = 0
    boundaries = [0., delta, .25, .75, 1.]
    t, wt = leggauss(order)
    pts = [(u + (1 + t) * (v - u) / 2, wt * (v-u)/2)
           for u, v in zip(boundaries[:-1], boundaries[1:])]
    z = np.concatenate([p[0] for p in pts])[:, None]
    weight = np.concatenate([p[1] for p in pts])[:, None]

    def field(z):
        l = 4*z - 2
        h = np.maximum(1-l*l, 0)
        r = amp*h**6
        d = -48*amp*l*h**5
        e = 192*amp*h**4*(10*l*l-h)
        y = z + r*c
        A, B = -k*r*s, 1+d*c
        assert B.min() > 0.04
        G = (1 + A*A)/B
        Gz = (2*A*(-k*d*s) - G*e*c)/B
        D = np.sqrt(1-d*d)
        Dz = -d*e/D
        K = 1/D + (k*r)**2/(1+D)
        Kz = -Dz/D**2 + 2*k*k*r*d/(1+D) - (k*r)**2*Dz/(1+D)**2
        slope = Gz - Kz/K*G + k*k*r*c
        assert np.max(abs(slope.mean(axis=1))) < 3e-9
        ph = np.fft.ifft(np.fft.fft(slope)*inv).real + drift*z*z*(3-2*z)
        return ph, slope, A, B, K, y

    psi, slope, A, B, K, y = field(z)
    dz = 2.e-6
    psi_z = (field(z+dz)[0] - field(z-dz)[0])/(2*dz)
    px = slope - A*psi_z/B
    py = psi_z/B
    J = 1/np.sum(weight/K)
    tx, ty = J*A/(B*K), -J/(B*K)
    b = a*np.sqrt(np.maximum(y, delta))
    R2 = b*b+psi*psi
    common = 2*psi*(1/(a*a+psi*psi)-1/R2)
    bx = common*px
    by = common*py - (y > delta)*a*a/R2
    H = (y > delta)*a*a/b*np.arctan(psi/b)
    L = -math.log(delta)
    def avg(g):
        return np.sum((weight*B*g).mean(axis=1))
    gradient = avg(tx*tx+ty*ty)
    diffusion = avg(tx*bx+ty*by)
    horizontal = -avg(H*tx)
    I = avg((px*px+py*py)/R2)
    assert np.sqrt(avg(bx*bx+by*by)) <= 2*np.sqrt(I)+np.sqrt(1/delta-1)+1.e-8
    assert avg(H*H) <= math.pi**2*a*a*L/4
    rel = abs((diffusion+horizontal)/(J*L)-1)
    return np.array([J, abs(gradient/J-1), rel, abs(horizontal)/(J*L)])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    cases = [(m,c,d,z,a) for m in (1,3,8) for c in (.025,.0625)
             for d in (0.,1.75,-.8) for z,a in ((1/16,4.),(1/64,12.))]
    print("Cases", len(cases))
    for nx,order in [(256,128),(512,256)]:
        out=np.array([solve(*case,nx,order) for case in cases])
        print("Grid",nx,order,"heat range %.8f .. %.8f" %
              (out[:,0].min(),out[:,0].max()))
        print("Max errors energy %.3g, signed balance %.3g, active term %.6f" %
              tuple(out.max(axis=0)[1:]))
    assert out[:,1].max()<2e-9 and out[:,2].max()<2e-7
    assert out[:,3].max()>.01
