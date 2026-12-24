"""Tests of the tilted kernel, quaternion Hessian and reversed orientation."""
from math import sin, cos, sqrt, exp
from random import Random
import json
assert __debug__
rng = Random(6459)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def scale(a, s):
    return tuple(x*s for x in a)


def minus(a, b):
    return tuple(x-y for x, y in zip(a, b))


def norm(q):
    return sqrt(dot(q, q))


def unit(d):
    q = [rng.uniform(-1, 1) for i in range(d)]
    return scale(q, 1/norm(q))


def cross(a, b):
    return tuple(a[j-2]*b[j-1]-a[j-1]*b[j-2] for j in range(3))


def mul(a, b):
    u, v = a[1:], b[1:]
    return (a[0]*b[0]-dot(u, v),)+tuple(a[0]*x+b[0]*y+z
             for x, y, z in zip(v, u, cross(u, v)))


def inverse(q):
    return (q[0],)+scale(q[1:], -1)


def act(q, b):
    return mul(mul(q, b), inverse(q))


def prod(items):
    q = (1, 0, 0, 0)
    for x in items:
        q = mul(q, x)
    return q


def phase(b, t):
    return (cos(t),)+scale(b[1:], sin(t))


wrong_sign = wrong_prefix = wrong_tilt = 0
for i in range(120):
    beta = 1+i % 11
    x, y, u = unit(4), unit(4), unit(4)
    d = minus(x, y)
    shifted = minus(d, scale(u, 1/beta))
    lhs = beta*dot(x, y)+dot(u, d)
    rhs = beta+dot(u, u)/(2*beta)-beta*dot(shifted, shifted)/2
    assert abs(lhs-rhs) < 1e-12
    wrong_tilt += int(abs(lhs-(rhs-dot(u, u)/(2*beta))) > .01)
    U = [unit(4) for k in range(4)]
    A = (0,)+unit(3)
    coeff = [rng.uniform(-1, 1) for k in range(4)]

    def word(t):
        v = [mul(phase(A, c*t), q) for c, q in zip(coeff, U)]
        return prod([v[0], v[1], inverse(v[2]), inverse(v[3])])

    factors = [U[0], U[1], inverse(U[2]), inverse(U[3])]
    dirs = [act(prod(factors[:j+int(j >= 2)]), A) for j in range(4)]
    bad = [act(prod(factors[:j]), A) for j in range(4)]
    weights = [v if j < 2 else -v for j, v in enumerate(coeff)]
    Q = word(0)
    def hessian(axes, sign):
        v = dot(weights, weights)*Q[0]
        for j in range(4):
            for k in range(j+1, 4):
                a, b = axes[j][1:], axes[k][1:]
                v += 2*weights[j]*weights[k]*(dot(a, b)*Q[0]+sign*dot(cross(a, b), Q[1:]))
        return v

    h = 0.0002
    numerical = -(word(h)[0]+word(-h)[0]-2*Q[0])/h**2
    assert abs(numerical-hessian(dirs, 1)) < 3e-6
    wrong_sign += int(abs(numerical-hessian(dirs, -1)) > .001)
    wrong_prefix += int(abs(numerical-hessian(bad, 1)) > .001)

    # Face 0,1,2 inverse,3 inverse with its first axis reflected.
    reflected = prod([inverse(U[0]), U[3], U[2], inverse(U[1])])
    assert norm(minus(reflected, act(inverse(U[0]), inverse(Q)))) < 1e-12
    # If all axes are identical, the frame generator is invariant.
    path = prod(U)
    relative = act(inverse(path), A)
    for t in (-.2, .3):
        changed = mul(phase(A, t), path)
        assert norm(minus(act(inverse(changed), A), relative)) < 1e-12
assert min(wrong_tilt, wrong_prefix, wrong_sign) > 80
print(json.dumps(dict(trials=120, tilt_controls=wrong_tilt,
                      reversed_edge_controls=wrong_prefix, cross_sign_controls=wrong_sign)))
