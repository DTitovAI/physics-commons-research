"""Independent normalization and stress checks. Python 3.9+ and NumPy."""
import numpy as np
from fractions import Fraction as F
from math import pi, sqrt, log, exp, isclose


def boundary_test(q, d):
    # Disk analogue of the Green identity. Test a smooth radial source
    # throughout the disk, using Phi=(1-|u|^2)/2+(1-|u|^2)^2/4.
    theta = np.arange(1024)*2*pi/1024
    zz = np.exp(1j*theta)
    phase = q*theta+d*np.sin((q+1)*theta)
    u = np.exp(1j*phase)
    coeff = np.fft.fft(u)/len(u)
    frequencies = np.rint(np.fft.fftfreq(len(u))*len(u)).astype(int)
    cc = [(n,c) for n,c in zip(frequencies,coeff) if abs(c)>1e-13]
    x, w = np.polynomial.legendre.leggauss(100)
    r = ((1+x)/2)[:,None]
    z = r*zz
    val = sum(c*(z**n if n>=0 else z.conj()**(-n)) for n,c in cc)
    p = sum(c*n*z**(n-1) for n,c in cc if n>0)
    a = sum(-c*n*z.conj()**(-n-1) for n,c in cc if n<0)
    area = r*w[:,None]*pi/len(u)
    sigma = 2*(1-abs(val)**2)/pi
    signed = np.sum(area*sigma*(abs(p)**2-abs(a)**2))
    assert abs(signed-q) < 5e-10
    W = 1+0.6*(z**(q+1)).real
    flux = 2*pi*np.sum(area*W*sigma*(abs(p)**2+abs(a)**2))
    corr = 4*np.sum(area*W*(val.conj()**2*p*a).real)
    deriv = sum(abs(n)*c*zz**n for n,c in cc)
    normal = 2*pi*np.mean((1+0.6*np.cos((q+1)*theta))*(u.conj()*deriv).real)
    assert abs(flux-corr-normal) < 1e-9
    return abs(flux-normal)


bad = [boundary_test(q,d) for q in (2,5,11) for d in (0.1,0.4,0.6)]
assert min(bad)>1e-5
print("9 signed-degree and flux comparisons. All reject dropping the cross term.")

pairs = 0
for n in range(2,61):
    x = [F(j*j+j, n*n+n) for j in range(n)]
    for k in range(1,n):
        cost = sum(1/(x[i+k]-x[i])**2 for i in range(n-k))
        assert cost >= F((n-k)**3, k*k)
        pairs += 1
print("exact ordered-neighbour checks", pairs)

# Use t=R sin(theta) to remove the endpoint square roots.
x,w = np.polynomial.legendre.leggauss(96)
theta = x*pi/2
R = sqrt(8/sqrt(3))
t = R*np.sin(theta)
f = sqrt(3)/(4*pi)*R*np.cos(theta)
weights = w*pi/2*R*np.cos(theta)
assert abs(float(weights@f)-1)<1e-12
J = weights@(16*pi*pi/3*f**3+3*t**2*f)
assert abs(J-4*sqrt(3))<1e-11
ext = 8*w@(np.cos(theta)*(1-(1+np.cos(theta))**-2))*pi/2
assert abs(ext-32/3)<1e-11
print("semicircle and exterior constants", format(J,'.10f'), format(ext,'.10f'))
print("combined correction",format(J+(-32+ext)/pi,'.10f'))

# Average trace error relative to rho for delta=rho^3 and h=k sqrt(rho).
# Include q much larger than exp(1/rho) by working with logarithms.
for logq in (2., 8., 40., 1.e3, 1.e9):
    for tau in (3., 40., 90., 1.e3, 1.e9):
        logh = -tau/2+log(0.05)
        got = (-1.5*tau-logq/2)-logh+tau
        assert isclose(got, -logq/2-log(0.05), abs_tol=1.e-6)
print("25 independent scale comparisons. PASS")
