"""Exact algebra and deterministic quadrature aids for PC-6890. Python 3."""
from math import comb, cos, factorial, pi, sqrt, exp, fsum
from fractions import Fraction as F

def free(k):
    # Repeated multiplication by v in the probabilists' Hermite basis.
    b = {0: 1}
    for _ in range(2*k+1):
        a = {}
        for m, w in b.items():
            a[m+1] = a.get(m+1, 0) + w
            if m:
                a[m-1] = a.get(m-1, 0) + m*w
        b = a
    assert F(b.get(3, 0), b[1]) == F(k, 3)
    return sum(F(w*w*factorial(m), m*b[1]**2) for m, w in b.items())

assert [free(k) for k in range(3)] == [1, F(11, 9), F(449, 225)]
for k in range(2, 21):
    assert free(k) >= 1 + F(2*k*k, 9) > F(3, 2)
print('Free c1, c3, c5:', *(free(k) for k in range(3)))
assert F(9*945, 16) < 24**2
d = F(96, 1000)
signed = 1 + (d/(1-d))**2
assert signed < F(1012, 1000) < free(1)
print('Signed cubic equilibrium ratio upper bound:', signed, f'{float(signed):.9f}')

# Differentiate F = -2 (v^2/2 + cos x) sin x + sin x cos x in (x,v).
# Check both Hamiltonian pieces on rational unit-circle points.
def exact_check():
    neg = 0
    for j in range(-11, 12):
        t = F(j, 7)
        s, c = 2*t/(1+t*t), (1-t*t)/(1+t*t)
        for v in [F(q, 3) for q in range(-8, 9)]:
            fx = 2*s*s - 2*(v*v/2+c)*c + c*c - s*s
            fv = -2*v*s
            target = -v**3*c - v
            assert v*fx + s*fv == target
            neg += v*fx - s*fv != target
    assert neg > 0
    print('Exact Hamiltonian derivative points: 391. Wrong-sign mismatches:', neg)
exact_check()

# K as a polynomial in E. Verify K-K' = J using the moments of cos x.
for k in range(10):
    B = max(2, 6*k)
    J = [F(0)]*(k+1)
    for i in range(0, k+1, 2):
        J[k-i] = 2**k * comb(k, i) * (-B)**i * F(comb(i, i//2), 2**i)
    K = [sum(J[i]*F(factorial(i), factorial(j)) for i in range(j, k+1))
         for j in range(k+1)] + [0]
    assert all(K[j] - (j+1)*K[j+1] == J[j] for j in range(k+1))
    if k == 1:
        assert K == [2, 2, 0]
print('Exponential-tail polynomials verified through odd order 19.')

def cubic(B, n):
    # Midpoint rules for angle and y=sqrt(E-B), 0<y<6.
    shifts = [B*(1-cos(2*pi*(i+0.5)/n)) for i in range(n)]
    raw = []
    for i in range(n):
        y = 6*(i+0.5)/n
        x = y*y
        V = fsum(sqrt(2*(x+z)) for z in shifts)/n
        raw.append((x, 2*y*exp(-x)/V))
    a, b, c = [fsum(w*(B+x+1)**j for x, w in raw) for j in range(3)]
    return a*c/(b*b)

for B in [0, 2, 6]:
    a, b = (cubic(B, n) for n in (400, 1200))
    print(f'Illustration B={B}, coarse={a:.8f}, fine={b:.8f}')
    assert abs(a-b) < 2e-5
    if B == 0:
        assert abs(b-11/9) < 1e-9
    else:
        assert 1 < b < 1+1/(B+1)**2
print('Only the iterated limit is illustrated. No simulation of the driven process.')
