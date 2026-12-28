"""Rational enclosures for all hybrid splits of ten input moments."""
from fractions import Fraction as F
from math import comb, lcm
from functools import lru_cache
from moments import cubic
from certify import moments_at, log_bounds, print_dec, upper_approx, direct


def modified(g, r, k):
    # Integral of cos^(2r)(theta/2) cos(k theta)
    return sum(comb(2*r, r+a)*g[abs(k+a)] for a in range(-r, r+1))/F(4**r)


def coefficients(power, terms, stride=1):
    # First terms of (1-(1-t^stride)/2)^(-power)
    # Common denominator 2^(terms-1), coefficients in ordinary powers of t.
    arr = [0]*(stride*(terms-1)+1)
    mass = 0
    for i in range(terms):
        v = comb(power+i-1, i) << (terms-1-i)
        mass += v
        for k in range(i+1):
            arr[k*stride] += (-1)**k*comb(i, k)*v
    return arr, F(mass, 2**(terms-1+power))


@lru_cache(maxsize=None)
def integrate(j, r):
    # Bracket integral of a nonnegative polynomial by using geometric factors.
    p, q = 106, 63
    a, sa = coefficients(2*r, p)
    b, sb = coefficients(2, q, j)
    den = 2**(p+q+1)
    c = [0]*(len(a)+len(b)-1)
    for k, v in enumerate(a):
        for l in range(0, len(b), j):
            c[k+l] += v*b[l]
    m = lcm(*range(1, len(c)+r+2*j))
    weights = [F(sum(v*(m//(l+k+r)) for l, v in enumerate(c)), m*den)
               for k in range(2*j+1)]
    # Relative loss in the positive integrand at most 1-sa*sb.
    assert 0 < sa*sb <= 1 and 1-sa*sb < F(1, 10**14)
    return weights, sa*sb


def mixed(g, j):
    r = len(g)-j
    if r == 0:
        return upper_approx(g)
    lo, hi = direct(g[:r])
    w, retained = integrate(j, r)
    v = modified(g, r, 0)*(w[0]-w[2*j])
    v += 2*sum(modified(g, r, k)*(w[k]-w[2*j-k]) for k in range(1, j))
    assert v >= 0
    return lo-v/retained, hi-v


def main():
    data = cubic()
    n = len(data)
    print("order", n-1, "all splits. Shown values are U minus 3K.")
    print("y  direct  filter  j  best_lo  best_hi")
    for y in [F(1), F(4, 5), F(7, 10), F(3, 5), F(1, 2), F(41, 100), F(1, 3), F(1, 4), F(0)]:
        g = moments_at(data, y)
        vals = [mixed(g, j) for j in range(1, n+1)]
        a, b = direct(g)
        assert a <= vals[0][1] and b >= vals[0][0]
        assert all(0 <= hi-lo < F(1, 10**13) for lo, hi in vals)
        best, j = min((v[1], j) for j, v in enumerate(vals, 1))
        low = min(v[0] for v in vals)
        if y == F(3, 5):
            assert j == 5 and all(idx == j or lower > best for idx, (lower, _) in enumerate(vals, 1))
            assert F(3378576513, 10**10) < low <= best < F(3378576514, 10**10)
        print(y, print_dec(b, True), print_dec(vals[-1][1], True), j,
              print_dec(low), print_dec(best, True))
    print("hybrid interval checks passed")


if __name__ == "__main__":
    assert __debug__
    main()
