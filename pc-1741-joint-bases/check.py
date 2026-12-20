"""Exact sphere hull, visibility and budget checks. Run with Python 3.9+."""
from pathlib import Path
import json
from itertools import combinations
from fractions import Fraction as F
from math import isqrt, factorial, prod

def require(p):
    if not p:
        raise ValueError('certificate failed')

def sphere(u, v):
    h = 10**6
    return (2*u*h, 2*v*h, h*h-u*u-v*v, h*h+u*u+v*v)

def neg(p):
    x, y, z, h = p
    return (-x, -y, -z, h)

def diff(b, a):
    return tuple(b[i]*a[3]-a[i]*b[3] for i in range(3))

def cross(u, v):
    x, y, z = u
    a, b, c = v
    return (y*c-z*b, z*a-x*c, x*b-y*a)

def dot(u, v):
    return u[0]*v[0]+u[1]*v[1]+u[2]*v[2]

def hull(V, bound):
    require(all(p[3] > 0 and dot(p, p) == p[3]**2 for p in V))
    require(all(any(diff(b, a)) for a, b in combinations(V, 2)))
    count = 0
    least = F(1)
    for a, b, c in combinations(V, 3):
        n = cross(diff(b, a), diff(c, a))
        n2 = dot(n, n)
        require(n2 > 0)
        t = dot(n, a)
        pos = negside = False
        for p in V:
            side = a[3]*dot(n, p)-t*p[3]
            if side > 0:
                pos = True
            elif side < 0:
                negside = True
            if pos and negside:
                break
        if pos and negside:
            continue
        require(pos or negside)  # full affine dimension
        require(t < 0 if pos else t > 0)  # origin strictly inside
        count += 1
        r2 = F(t*t, n2*a[3]**2)
        require(r2 >= bound**2)
        least = min(least, r2)
    require(count > 0)
    print('vertices', len(V), 'supporting triples', count,
          'inradius times 1e6 rounded down', isqrt((least*10**12).__floor__()))
    return len(V)

def main():
    A, B, C = json.loads(Path(__file__).with_name('nets.json').read_text())
    U, V, W = [[sphere(u, v) for u, v in L] for L in (A, B, C)]
    b1, b2, b3 = [F(j, 10**6) for j in (947532, 948714, 924471)]
    n1, n2, n3 = hull(U, b1), hull(V, b2), hull(W+list(map(neg, W)), b3)
    e1, e2 = (1-b1)/2, (1-b2)/2
    t = max((1-e2)*e1, e2)
    eta = (1-3*t+b3*(1-2*t))/2
    m = (n1*(n2-1)+1)*(n3//2)
    require(t == F(25643, 10**6) and eta == F(900064790147, 10**12))
    require(m == 40834)
    print('t', t, 'alpha', 1-3*t, 'visibility', eta, 'bases at most', m)
    lo, hi = F(314159, 100000), F(314160, 100000)
    require(9*lo**2/(8*10**2) > F(1, 10) > 9*hi**2/(8*11**2))
    for delta, need in [(F(1, 10), 488), (1-eta, 489)]:
        cap = 2*delta**3*(1+delta/(4-2*delta))
        require((need-1)*cap < 1 <= need*cap)
        print('visibility', 1-delta, 'necessary budget at least', need)
    # Cube of the asymptotic upper endpoint is 25 pi^3 / (12 sqrt(3)).
    require(25**2 * hi**6 < 12**2 * 3 * F('3.342')**6)
    require(F('0.7937')**3 < F(1, 2))
    for d in range(3, 36):
        s = d*(d-1)//2
        simplex = F(prod(factorial(j) for j in range(1, d)), factorial(s))
        require(simplex <= F(6, d)**s and d**d <= 3**s)
        N = 4*192**s*((d**3+1)*(1+192*d**3)+1)
        require(2*128**s*N <= 2**(23*s))
    print('scaled endpoints strictly inside (0.7937, 3.342)')
    print('dimension estimates spot-checked for d = 3 through 35')
    old = (4*11*12)**3
    print('old sufficient budget', old, 'budget ratio rounded down', old//m)

if __name__ == '__main__':
    main()
