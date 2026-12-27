"""Deterministic finite checks. Run with Python 3.9+ without -O."""
from fractions import Fraction as F
from math import pi, sqrt, asinh, sin, cos, exp
from itertools import product
from random import Random

assert __debug__
unit = (1., 0., 0., 0.)
zero = (0., 0., 0., 0.)
axes = [(0., 1., 0., 0.), (0., 0., 1., 0.), (0., 0., 0., 1.)]
o, x, y = (0, 0), (1, 0), (0, 1)
sites = [x, y]


def network(k):
    vertices = list(product(range(-k, k + 1), repeat=2))
    edges = [(z, (z[0]+a, z[1]+b)) for z in vertices for a, b in sites
             if (z[0]+a, z[1]+b) in vertices]

    def potentials(free):
        active = [z for z in vertices if (z != o if free else max(map(abs, z)) < k)]
        n = len(active)
        m = [[F(0)]*(n+2) for _ in active]
        for r, z in enumerate(active):
            for i, w in enumerate(sites):
                m[r][n+i] = F(int(z == w)-int(z == o))
        for a, b in edges:
            for z, w in [(a, b), (b, a)]:
                if z in active:
                    row = m[active.index(z)]
                    row[active.index(z)] += 1
                    if w in active:
                        row[active.index(w)] -= 1
        for i in range(n):
            pivot = m[i][i]
            m[i] = [v / pivot for v in m[i]]
            for j in range(n):
                if i != j and m[j][i]:
                    c = m[j][i]
                    m[j] = [a-c*b for a, b in zip(m[j], m[i])]
        return [{z: m[active.index(z)][n+i] if z in active else F(0)
                 for z in vertices} for i in range(2)]

    d, f = potentials(False), potentials(True)
    for pots in [d, f]:
        for i, u in enumerate(pots):
            for z in vertices:
                if pots is d and max(map(abs, z)) == k:
                    continue
                assert sum((u[a]-u[b])*(int(z == a)-int(z == b))
                           for a, b in edges) == int(z == sites[i])-int(z == o)
            for j, v in enumerate(pots):
                assert sum((u[a]-u[b])*(v[a]-v[b]) for a, b in edges) == u[sites[j]]-u[o]
    for sign in [-1, 1]:
        lo, hi = [h[0][x]-h[0][o]+sign*(h[0][y]-h[0][o]) for h in (d, f)]
        assert lo < .5+sign*(.5-1/pi) < hi
    print('K', k, 'diagonal', d[0][x]-d[0][o], '< 1/2 <', f[0][x]-f[0][o])
    return vertices, edges, d, f


def mul(v, w):
    a, b, c, d = v
    e, f, g, h = w
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inv(v):
    return v[:1]+tuple(-a for a in v[1:])


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def rot(axis, t):
    r = sqrt(dot(axis, axis))
    return (cos(t*r),)+tuple(a*sin(t*r)/r for a in axis[1:]) if r else unit


def adj(p, a):
    q = mul(mul(p, a), inv(p))
    return (0.,)+q[1:]


def finite_cuts():
    vertices, edges, d, f = network(2)
    network(3)
    rng = Random(14102)

    def sample():
        u = tuple(rng.uniform(-1, 1) for _ in range(4))
        return tuple(a/sqrt(dot(u, u)) for a in u)

    source = {z: sample() for z in vertices}
    source[o] = unit
    dirs = {e: (0.,)+sample()[1:] for e in edges}
    # Every independent edge variation around a nontrivially framed flat array.
    def corrected(t):
        links = {(a,b): mul(source[a], mul(rot(dirs[a,b],t),inv(source[b])))
                 for a,b in edges}
        p = {o: unit}
        for z in sorted(vertices, key=lambda u: sum(map(abs, u))):
            if z == o:
                continue
            j = int(z[1] != 0)
            w = list(z)
            w[j] -= 1 if z[j] > 0 else -1
            w = tuple(w)
            p[z] = mul(links[z,w] if (z,w) in links else inv(links[w,z]), p[w])
        out = []
        for i, z in enumerate(sites):
            corrections = [0.]*4
            for a, b in edges:
                c = mul(inv(p[a]), mul(links[a,b],p[b]))
                for j in range(1,4):
                    corrections[j] += float(f[i][a]-f[i][b])*c[j]
            out.extend(a+b for a,b in zip(p[z],mul(p[z],corrections)))
        return out

    eps = 1e-5
    deriv = [(a-b)/(2*eps) for a,b in zip(corrected(eps),corrected(-eps))]
    expected = [sum(float(f[i][a]-f[i][b])*mul(source[z],dirs[a,b])[j]
                    for a,b in edges) for i,z in enumerate(sites) for j in range(4)]
    assert max(abs(a-b) for a,b in zip(expected,deriv)) < 1e-7
    print('corrected path differential on a framed flat array OK')

    # Divergence in the variables of the second layer, for f = sc(p_x p_y*).
    def field(z, p):
        px, py = p[x], p[y]
        coef = [[dot(mul(px, a),py) for a in axes],
                [dot(px,mul(py, a)) for a in axes]]
        return tuple(sum(float(d[i][z])*coef[i][j]*adj(p[z],a)[b]
                         for i in range(2) for j,a in enumerate(axes)) for b in range(4))

    def move(z, axis, t):
        g = rot(axis, t)
        return {w: mul(g if z == w else unit, mul(source[w],inv(g) if z == o else unit))
                for w in vertices}

    def single(z,p):
        return tuple(sum(float(d[0][z])*mul(p[x],a)[0]*adj(p[z],a)[b]
                         for a in axes) for b in range(4))

    for _ in range(12):
        source = {z: sample() for z in vertices}
        source[o] = unit
        div = sum((dot(axis,field(z,move(z,axis,eps)))-
                   dot(axis,field(z,move(z,axis,-eps))))/(2*eps)
                  for z in vertices for axis in axes)
        res = d[0][x]+d[1][y]-d[0][y]-d[1][x]
        assert abs(div+3*float(res)*dot(source[x],source[y])) < 1e-7
        div_single = sum((dot(axis,single(z,move(z,axis,eps)))-
                          dot(axis,single(z,move(z,axis,-eps))))/(2*eps)
                         for z in vertices for axis in axes)
        assert abs(div_single+3*float(d[0][x]-d[0][o])*source[x][0]) < 1e-7
        assert d[0][o] != 0
    print('reverse divergence and two-site mixed term OK in 12 frames')


def force():
    # Midpoint integration of the rescaled differenced kernel.
    def scaled(r):
        n = 8192
        t = min(36., pi*r)
        acc = 0.
        for j in range(n):
            q = (j+.5)*t/n/r
            a = 2*asinh(sin(q/2))
            acc += exp(-r*a)*2/(exp(a)+1)
        return 1.5*acc*t/(pi*n)
    from math import log,sinh
    n = 65536
    r = 128
    def kernel(q):
        a = 2*asinh(sin(q/2))
        return (1-exp(-r*a))/sinh(a)
    rr = sum(kernel((i+.5)*pi/n) for i in range(n))/n
    offset = pi*rr-log(r)
    assert abs(offset-.5772156649015329-1.5*log(2)) < 1e-5
    print('pi R_eff(128) - log(128)', f'{offset:.6f}')
    assert F(3,2)*F(1,2) == F(3,4)
    assert abs(.75/pi*2-1.5/pi) < 1e-14
    assert abs(scaled(1)-1.5*(2-4/pi-.5)) < 2e-7
    assert abs(scaled(4096)-1.5/pi) < .0001
    print('scaled rate differences at R=1,64,4096', *(f'{scaled(r):.6f}' for r in (1,64,4096)))


def odd_correlation():
    # A finite reflected process with a nonzero odd remainder.
    trans = [[F(3,4),F(1,4)],[F(1,4),F(3,4)]]
    cov = []
    for lag in range(1,8):
        total = F(0)
        for path in product(range(2), repeat=lag+2):
            w = F(1,2)
            for a,b in zip(path,path[1:]):
                w *= trans[a][b]
            total += w*(path[1]-path[0])*(path[-1]-path[-2])
        assert total == -F(1,2**(lag+3))
        cov.append(total)
    print('odd bond covariance, lags 1 through 7', *(str(z) for z in cov))


if __name__ == '__main__':
    finite_cuts()
    force()
    odd_correlation()
