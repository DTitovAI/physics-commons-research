"""Exact tests for the two algebraic identities behind the amplitude argument."""
from fractions import Fraction as Q
from random import Random

# Rational real and imaginary parts. No floating point in this file.
class C:
    def __init__(self, x, y=0):
        self.x, self.y = Q(x), Q(y)
    def __add__(self, z):
        z = lift(z)
        return C(self.x+z.x, self.y+z.y)
    __radd__ = __add__
    def __neg__(self):
        return C(-self.x, -self.y)
    def __sub__(self, z):
        return self + (-lift(z))
    def __mul__(self, z):
        z = lift(z)
        return C(self.x*z.x-self.y*z.y, self.y*z.x+self.x*z.y)
    __rmul__ = __mul__
    def __truediv__(self, z):
        z = lift(z)
        return self * C(z.x, -z.y) * (1 / realdot(z, z))

def lift(a):
    return a if isinstance(a, C) else C(a)

def realdot(a, b):
    return a.x*b.x + a.y*b.y

def vector(d, func):
    return [func(i) for i in range(d)]

def matrix(d, func):
    return [[func(i, j) for j in range(d)] for i in range(d)]

def jet(d, rng):
    def number():
        return C(rng.randint(-4, 4), rng.randint(-4, 4))
    h = number()
    if realdot(h, h) == 0:
        h = C(1)
    m = matrix(d, lambda i, j: number())
    return (h, vector(d, lambda i: number()),
            matrix(d, lambda i, j: m[min(i, j)][max(i, j)]),
            vector(d, lambda i: number()))

def mix(a, f, b, g):
    if isinstance(f, C):
        return a*f+b*g
    return [mix(a, u, b, v) for u, v in zip(f, g)]

def formula(jet0, P):
    h, dh, hh, jh = jet0
    D = range(len(dh))
    w = [a/(P*h) for a in dh]
    M = [[a/(P**2*h) for a in row] for row in hh]
    tr = sum(M[i][i] for i in D)
    return [(jh[i]/(P**3*h)-tr*w[i]).x
            + 2*sum((M[i][k]-w[i]*w[k]).y*w[k].y for k in D)
            for i in D]

def density(jet0, P):
    # Independent differentiation of sqrt(r), with r=h*conj(h).
    h, dh, hh, jh = jet0
    D = range(len(dh))
    r = realdot(h, h)
    dr = [2*realdot(h, a) for a in dh]
    dd = [[2*(realdot(dh[i], dh[k])+realdot(h, hh[i][k]))
           for k in D] for i in D]
    lap = sum(dd[k][k] for k in D)
    dlap = [2*(realdot(h, jh[i])
             +sum(realdot(dh[i], hh[k][k])+2*realdot(hh[i][k], dh[k])
                  for k in D)) for i in D]
    return [(dlap[i]/(2*r)-lap*dr[i]/(2*r*r)
             -sum(dd[i][k]*dr[k] for k in D)/(2*r*r)
             +sum(t*t for t in dr)*dr[i]/(2*r**3))/P**3 for i in D]

def main():
    assert __debug__
    rng = Random(2552)
    counts = [0, 0, 0]
    for d in (1, 2, 3, 5):
        for sample in range(24):
            f, g = jet(d, rng), jet(d, rng)
            P = rng.randint(1, 11)
            direction = C(3, 4)/5
            start = C(2, -1)/7
            y = []
            for k in range(5):
                x = start + k*direction
                h = mix((C(1)-x)/f[0], f, x/g[0], g)
                r = density(h, P)
                assert r == formula(h, P)
                counts[0] += 1
                y.append(r)
            V = [direction*(b/(P*g[0])-a/(P*f[0]))
                 for a, b in zip(f[1], g[1])]
            cubic = [-2*sum((v*w).y*w.y for w in V) for v in V]
            for order in range(1, 5):
                y = [[b-a for a,b in zip(u,v)] for u,v in zip(y, y[1:])]
                if order == 3:
                    assert y[0] == y[1] == [6*a for a in cubic]
                    counts[1] += 1
                if order == 4:
                    assert y == [[0]*d]
                    counts[2] += 1
    print('Exact density vs normalized jets:', counts[0], 'passed')
    print('Exact directional cubic and fourth differences:', *counts[1:], 'passed')
    # Countercheck that the degree can really drop on a real-only line.
    a, b = C(0, -2), C(1, 1)*C(0, -2)
    assert (a*a).y*a.y == 0 and (b*b).y*b.y != 0
    print('Real-line degeneracy and complex-direction control: passed')
    # In joint mass-scaled coordinates take 3 particle and 2 bath axes.
    # The two normalized first jets differ only in axis 1 at the limit.
    # Direction 1+i is sqrt(2) times the unit direction in Section 8.
    for i in range(12):
        d = 5
        _, u, H, J = jet(d, rng)
        _, _, K, L = jet(d, rng)
        v = list(u)
        v[0] = v[0]+C(0, -2)
        f = (C(1), u, H, J)
        g = (C(1), v, K, L)
        a = []
        for j in range(4):
            t = C(j, j)
            a.append(density(mix(C(1)-t, f, t, g), 1)[0] + 10**12*(i+1))
        assert a[3]-3*a[2]+3*a[1]-a[0] == -6*32
    print('Joint first component, unrestricted higher jets and added fields: 12 passed')

if __name__ == '__main__':
    main()
