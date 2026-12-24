"""Small finite, noncommuting 3 by 3 checks of the transport and face conventions."""
import cmath
import json
from itertools import product
from math import sin, cos, sqrt
assert __debug__
I = range(3)


def mat(fun):
    return tuple(tuple(fun(i, j) for j in I) for i in I)


def adj(a):
    return mat(lambda i, j: a[j][i].conjugate())


def mul(a, *args):
    for b in args:
        a = mat(lambda i, j: sum(a[i][k]*b[k][j] for k in I))
    return a


def add(a, b, c=1):
    return mat(lambda i, j: a[i][j]+c*b[i][j])


def inner(a, b):
    return sum((a[i][j].conjugate()*b[i][j]).real for i in I for j in I)


def dist(a, b):
    d = add(a, b, -1)
    return sqrt(inner(d, d))


def diag(vals):
    return mat(lambda i, j: vals[i] if i == j else 0)


def rotation(t):
    c, s = cos(t), sin(t)
    r = ((c, -s, 0), (s, c, 0), (0, 0, 1))
    p = ((1, 0, 0), (0, c, -s), (0, s, c))
    return mul(r, diag([cmath.exp(1j*t), cmath.exp(-1j*t), 1]), p)


def action(a, b):
    return mul(a, b, adj(a))


B = diag((1, 1, -2))
unit = diag((1, 1, 1))
F, H = rotation(.75), rotation(.38)
P, Q = action(F, B), action(H, B)
assert dist(mul(P, Q), mul(Q, P)) > .02
assert dist(unit, mul(F, adj(F))) < 1e-12


def expB(t):
    return diag([cmath.exp(1j*t*B[i][i]) for i in I])


def deriv(d):
    m = add(mul(d, P), mul(Q, d), -1)
    return mat(lambda i, j: 1j*m[i][j])


for k in range(1, 31):
    u, v, up, vp = [rotation(k*a) for a in (.11, -.24, .09, .7)]
    X, Y = adj(mul(u, vp, adj(up))), adj(v)

    def face(t):
        ut, upt = mul(action(F, expB(t)), u), mul(action(H, expB(t)), up)
        return inner(unit, mul(ut, vp, adj(upt), adj(v)))

    assert abs(face(0)-inner(X, Y)) < 1e-12
    e = .0001
    assert abs((face(e)-face(-e))/(2*e)-inner(X, deriv(Y))) < 1e-6
    assert abs((face(e)+face(-e)-2*face(0))/e**2+inner(deriv(X), deriv(Y))) < 2e-6
    assert abs(dist(X, Y)-dist(unit, mul(u, vp, adj(up), adj(v)))) < 1e-12


def gauge(v):
    return rotation(sum((1+i*i)*v[i] for i in I)*.051)


def field(v):
    return add(B, Q, (v[0]-v[1]+v[2])*.13)


def increment(s, d):
    err = 0
    for v, a in d.items():
        for i in I:
            w = tuple(v[j]+s*(i == j) for j in I)
            if w in d:
                err = max(err, dist(a, action(mul(gauge(v), adj(gauge(w))), d[w])))
    return err


s = 8
d = {v: action(gauge(v), field(v)) for v in product((0, s), repeat=3)}
while s > 1:
    before = increment(s, d)
    s //= 2
    new = {}
    for v in product(range(0, 9, s), repeat=3):
        nbrs = list(product(*[(x-s, x+s) if x % (2*s) else (x,) for x in v]))
        value = diag((0, 0, 0))
        for w in nbrs:
            value = add(value, action(mul(gauge(v), adj(gauge(w))), d[w]), 1/len(nbrs))
        assert dist(value, action(gauge(v), field(v))) < 1e-12
        new[v] = value
    d = new
    assert abs(increment(s, d)-before/2) < 1e-12

ties = 0
for x, y in product(range(-20, 21), repeat=2):
    a, b, c = sorted((x, y, -x-y))
    assert sqrt((a-2)**2+(b+1)**2+(c+1)**2) >= sqrt(a*a+b*b+c*c)+1-1e-10
    assert sorted((a-2, b+1, c+1))[1] == b+1
    ties += int(a == b or b == c)
print(json.dumps(dict(noncommuting_faces=30, flat_gauge_vertices=len(d),
                      refinements=3, spectra=41**2, spectra_with_ties=ties)))
