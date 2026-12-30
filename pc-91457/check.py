"""Finite diagnostics for PC-91457. Python 3.9+, NumPy. No network or data files."""
import math
import numpy as np

pi = math.pi
c = np.exp(-1j*pi/4)/2
phase = np.exp(2j*pi*np.arange(4096)/4096)

# Check the real modulation independently by angular quadrature.
def modulation(Z, F):
    q = (Z.conjugate()*F).real
    assert q > 0
    b0 = abs(F)**2/q
    ratio = (F-b0*Z)/Z.conjugate()/b0
    b = b0*(1-abs(ratio)**2)/abs(1-ratio*phase**2)**2
    y = (Z*phase).real
    f = b*y
    assert min(b) > 0 and abs(2*np.mean(f/phase)-F) < 1e-10
    assert abs(2*np.mean(f*y)-q) < 1e-10

for w in [0, 0.4, 1.6, 3.5]:
    for arg in [0, 0.13, 2.1]:
        z = 1.3*np.exp(1j*arg)
        modulation(z, (0.7+1j*w)*z)
print("real nonnegative modulation and averaged work: 12 cases OK")

# Exponential probe u(t)=exp((-s+i*a)t).  Compute the future integral
# directly on this eigenfunction, and separately integrate its spectrum.
v, weights = np.polynomial.legendre.leggauss(128)
x = (v+1)*pi/4
for s,a in [(0.5,-0.9), (1.2,0.4), (0.3,0.25), (2.1,0)]:
    expected = (c/np.sqrt(s-1j*a)).real/(2*s)
    integral = (pi/4)*sum(weights*2/(s*s+(np.tan(x)**2-a)**2)/np.cos(x)**2)
    assert abs(expected - integral/(4*pi)) < 1e-10
# Left bank of the slit: the pole survives continuation through the lower half-plane.
for t in [1.e-3,1.e-5,1.e-7]:
    p = -t+0.25j
    left = -np.sqrt(p)
    wrong = -left
    assert abs(-t/(left*(left+c.conjugate()))-2) < 10*t
    assert abs(-t/(wrong*(wrong+c.conjugate()))-2) > 1
print("radiating half-line: 4 probes OK; pole residue 2 on left, no pole on right")

# Evaluate (11) by direct convolution of coefficient arrays.
def leading(a,Z,F,der):
    z = a.copy()
    z[1,0] = Z
    src = -2j*np.sqrt(np.arange(6))[None,:]*a
    src[3,0] = F
    src[4,1] -= der
    out = np.zeros((5,11),complex)
    for j in range(5):
        for l in range(j+1):
            out[j] += np.correlate(src[l],z[j-l],mode='full')
    return (out+out[:,::-1].conjugate())/2

def harmonics(Z,F,A,der):
    a = np.zeros((5,6),complex)
    a[0,1] = A
    for j in range(1,5):
        residual = leading(a,Z,F,der)
        for m in range(1,j+1):
            a[j,m+1] = residual[j,5+m]/(1j*(np.sqrt(m+1)-1)*A)
    target = (Z.conjugate()*F).real-A*der
    expected = np.zeros((5,11))
    expected[4,5] = target
    assert np.max(abs(leading(a,Z,F,der)-expected)) < 2e-10
    # Direct phase evaluation including products above order four.
    def err(delta, coeff):
        modes = (delta**np.arange(5) @ coeff)[1:,None]*phase[None,:]**np.arange(1,6)[:,None]
        field = Z + np.sum(modes,axis=0)/delta
        source = F - 2j*delta**(-3)*np.sqrt(np.arange(1,6)) @ modes - delta*der*phase
        power = (field.conjugate()*source).real
        return np.max(abs(power-target))
    errors = [err(d,a) for d in (0.04,0.02,0.01)]
    assert errors[2] < 0.36*errors[0] and errors[2] < 0.5*target
    damaged = a.copy()
    damaged[1,2] *= -1
    assert err(0.01,damaged) > 100
    return errors

for Z,F,A,der in [(1,-1+0.3j,2,-1), (0.5j,0.4-0.7j,1.5,-1), (0.4+0.2j,0.8j,2,-0.2)]:
    err = harmonics(Z,F,A,der)
    print("orders 0..4 cancel; phase errors", *(f"{v:.4g}" for v in err))
print("flipping the second harmonic fails in every case")

# Test sign and real coefficient of the derivative term in (9) with a sideband.
for k in range(1,6):
    for nu in [-1.5,0.7]:
        for delta in [0.15,0.1]:
            exact = -np.sqrt(1j*(k/delta**4+nu))/(c*delta)
            approx = -2j*np.sqrt(k)/delta**3 - 1j*nu*delta/np.sqrt(k)
            assert abs(exact-approx) < 2*delta**5
            assert abs(exact+2j*np.sqrt(k)/delta**3) > 0.2*delta
print("fractional derivative: 20 sidebands OK")

# Second route. Integrate the finite rational Cauchy Gram matrix using
# partial fractions, avoiding any complex analytic continuation.
from fractions import Fraction as R
def pair_sum(m):
    r = [R(j+m,2*m) for j in range(m)]
    gram = [[1/(a+b) for b in r] for a in r]
    total = R(0)
    for j,a in enumerate(r):
        # Residues of the Laplace transform divided by sqrt(2a).
        v = [math.prod(-b-c for c in r[:j])/math.prod(c-b for c in r[:j+1] if c!=b)
             if b<=a else R(0) for b in r]
        g = [sum(x*y for x,y in zip(v,row)) for row in gram]
        assert all(x==0 for x in g[:j])
        assert sum(x*y for x,y in zip(v,g))*2*a==1
        real = sum(t*b/(b*b+R(1,4)) for t,b in zip(v,r))
        imag = sum(-t/(2*(b*b+R(1,4))) for t,b in zip(v,r))
        assert real**2+imag**2==1/(a*a+R(1,4))
        total += 2*a*(real**2+imag**2)
    assert total>=R(8*m,5)
    print("finite probe count",m,"limiting free gain",f"{float(total):.7f}")

for m in (1,2,5,10,20):
    pair_sum(m)
