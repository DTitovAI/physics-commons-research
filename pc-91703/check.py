"""Exact finite checks of the changes of variables and exponent budget."""
from fractions import Fraction as Q
from itertools import product
from random import Random

rng = Random(91703)
def vector(k):
    return tuple(Q(rng.randint(-20, 20), 9) for _ in range(k))

def dot(a, b):
    return sum(x*y for x, y in zip(a, b))

def affine(x, t, c, h):
    return tuple(h*(v+2*u*t) for v, u in zip(x, c)), h*h*t

def phi(y, p):
    x, t = y
    return dot(x, p)+t*dot(p, p)

cases = 0
for k, u in product(range(1, 11), [2, 4, 16, 256]):
    h = Q(1, u)
    r, R = u**2, u**4
    s = 1+Q(2, k)
    # Scaling of |Ef|^(2s) / S^(s-1), inverse Jacobian, child time and L2 norm
    assert 2*k*s-2*k*(s-1) == 2*k
    assert h**(2*k) * h**(-k-2) * r * h**(-k) == R
    assert 100*(k+1) - (2*(k+1)+2)*(s-1) > k+1+3
    exponent = Q(1)
    for _ in range(100):
        nxt = exponent*(s-1)/(4*s)
        eta = exponent*(s-1)/4
        assert exponent*(s-1)/(2*s)-eta/s == nxt > 0
        exponent = nxt
    for _ in range(21):
        x, t, v = vector(k), vector(1)[0], vector(k)
        c, cp = [tuple(h*rng.randrange(u) for _ in range(k)) for _ in range(2)]
        fine = tuple(w+h*z for w,z in zip(c,cp))
        y1 = affine(x,t,c,h)
        assert affine(*y1,cp,h) == affine(x,t,fine,h*h)
        xi = tuple(w+h*z for w,z in zip(c,v))
        assert phi((x,t),xi) == phi((x,t),c)+phi(y1,v)
        cases += 1
    # Use 3 < pi < 4.  L >= 16*k suffices for the variance bound.
    L = 16*k
    assert Q(1,2) + Q(2*16*k, L*L) < 1
    assert 4**2*4**2 < 2*3*8*3**2*2**2
print("Nested cap maps and phase identities:", cases)
print("Scaling, cutoff tails and slice margins:", 40)
print("Positive exponent steps:", 4000)
print("No test of the decoupling theorem or the infinite protocol class by sampling.")
