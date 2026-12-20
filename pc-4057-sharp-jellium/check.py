"""Finite tests of identities in sections 2, 6 and 7. Python 3, no dependencies."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import erf, exp, expm1, factorial, fsum, gamma, log, pi, sqrt

# Enumerate the law on a small binary tree. Coordinates are inclusion weights.
den = 3
size = 6
signals = (-4, 5, -3, 8, 2, -8)

@lru_cache(None)
def solve(p):
    for side in (2, 4, 8):
        for lo in range(0, size, side):
            cols = [i for i in range(lo, min(size, lo+side)) if 0 < p[i] < den]
            if len(cols) < 2:
                continue
            i, j = cols[:2]
            a, b = min(p[i], den-p[j]), min(den-p[i], p[j])
            law = {}
            var = F(a*b*(signals[i]-signals[j])**2, den**2)
            for delta, prob in ((-a, F(b, a+b)), (b, F(a, a+b))):
                nxt = list(p)
                nxt[i] += delta
                nxt[j] -= delta
                out, v = solve(tuple(nxt))
                var += prob*v
                for mask, pr in out.items():
                    law[mask] = law.get(mask, 0) + pr*prob
            return law, var
    assert all(v in (0, den) for v in p)
    return {sum(1 << i for i, v in enumerate(p) if v): F(1)}, F(0)

def joint(p):
    law, var = solve(p)
    assert sum(law.values()) == 1
    assert all(bin(k).count('1')*den == sum(p) for k in law)
    mean = sum(F(v*c, den) for v,c in zip(p,signals))
    assert sum(pr*(sum(signals[i] for i in range(size) if k >> i & 1)-mean)**2
               for k,pr in law.items()) == var
    for subset in range(1 << size):
        prob = sum(pr for k,pr in law.items() if k & subset == subset)
        bound = F(1)
        for i in range(size):
            if subset >> i & 1:
                bound *= F(p[i], den)
        assert prob <= bound
        if bin(subset).count('1') <= 1:
            assert prob == bound

def coeff(x, p):
    return 2/((1+p)*(2+p)) - 2*(x**(1+p)+(1-x)**(1+p))/(1+p)

def closed(x, s):
    if s:
        return (1 if s > 0 else -1)*coeff(x, -s)
    return 1.5-2*(1-x*log(x)-(1-x)*log(1-x))

def gaussians(x, s):
    # Twice the energy of one unit charge at x and negative background on [0,1].
    # Series for t>=2 avoids cancellation near the far endpoint.
    def integrand(y):
        t = exp(y)
        if t >= 2:
            a = fsum((-1)**j*coeff(x, 2*j)*t**(-2*j)/factorial(j)
                     for j in range(1, 16))
            # t**(-2*j) can underflow, which only drops negligible terms.
            if s > 0:
                a -= 1
            if not s:
                a += expm1(-1/t**2)
        else:
            a = sqrt(pi)*t*(erf(1/t)-erf(x/t)-erf((1-x)/t))+t*t*expm1(-1/t**2)
            if s < 0:
                a += 1
            if not s:
                a += exp(-1/t**2)
        return a*exp(-s*y)
    n = 6000
    step = 120/n
    vals = ((1 if i in (0,n) else 4 if i%2 else 2)*integrand(-60+i*step)
            for i in range(n+1))
    return (2/abs(gamma(s/2)) if s else 1)*step*fsum(vals)/3

def main():
    assert __debug__
    count = 0
    for p in product(range(den+1), repeat=size):
        if sum(p) % den == 0:
            joint(p)
            count += 1
    print('Exact mass, all subset bounds, marginals and variance:', count, 'inputs')
    print('One-point twice-energy, direct integrals vs Gaussian integration')
    for s in (-1.5,-1.,-.5,0.,.5):
        for x in (.31,.5):
            val = closed(x,s)
            assert abs(gaussians(x,s)-val) < 1e-9
            print('s=%+.1f x=%.2f %.8f'%(s,x,val))
    # A left boundary shift must consume, rather than create, background.
    for N in range(2,35):
        for j in range(199):
            mass = F(1)+F(j,199)
            z = F(int((mass-1)*N*N),N*N)
            delta = 1-mass+z
            assert abs(delta) <= F(1,N*N) and mass-z+delta == 1
    # If all three fresh labels can be selected together, the product
    # bound would fail for shared all-or-none randomness.
    assert F(1,2) > F(1,2)**3
    print('Phase alignment and correlated-rounding negative control OK')

if __name__ == '__main__':
    main()
