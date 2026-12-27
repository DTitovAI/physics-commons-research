"""High-precision diagnostics on finite sets of configurations, not a proof."""
from decimal import Decimal as D, getcontext
from functools import lru_cache
from itertools import product

getcontext().prec = 60
assert __debug__
zero, one = D(0), D(1)
rho = D(15)/16
gap = D(3)/20
K, M = 2**16, 2**27
tol = D("1e-46")
A, B = one/12, one/3
size = D("0.0000001")


def state(j, k):
    a, b = A+j*size, B+k*size
    return a+b, a*b


base = state(0, 0)


def flux(u):
    x, y = u
    return x*x-y, x*y


def update(v, u):
    return tuple(t+x-y for t, x, y in zip(u, flux(v), flux(u)))


@lru_cache(None)
def pair(a, b):
    # Df at midpoint is the exact averaged matrix.
    x, y = ((s+t)/2 for s, t in zip(a, b))
    d = (x*x-4*y).sqrt()
    r, t = (x-d)/2, (x+d)/2
    dx, dy = b[0]-a[0], b[1]-a[1]
    u, v = (dy-r*dx)/d, (t*dx-dy)/d
    speed = 2*r+t, r+2*t
    assert D(".45") <= speed[0] <= D(".55")
    assert D(".70") <= speed[1] <= D(".80")
    assert abs(dx-u-v)+abs(dy-u*t-v*r) < tol
    assert abs(flux(b)[0]-flux(a)[0]-u*speed[0]-v*speed[1]) < tol
    assert abs(flux(b)[1]-flux(a)[1]-t*u*speed[0]-r*v*speed[1]) < tol
    return (u*(1+t*t).sqrt(), v*(1+r*r).sqrt()), speed


def local():
    count = 0
    states = [state(i, j) for i, j in product((-3, 0, 2), repeat=2)]
    for l, r, b in product(states, repeat=3):
        y, z = update(l, r), update(r, b)
        u, v = pair(l, r)
        p, a = pair(r, b)
        q, e = pair(l, b)
        d = (abs(u[0])+abs(p[0]))*(abs(u[1])+abs(p[1]))
        cross = abs(u[0]*u[1])+abs(u[0]*p[1])+abs(u[1]*p[0])
        for k in (0, 1):
            rem = p[k]*(1-a[k])
            assert abs(pair(y, z)[0][k]-rem-u[k]*v[k]) <= 100*d+tol
            assert abs(pair(y, b)[0][k]-rem-q[k]*e[k]) <= 100*cross+tol
            assert abs(pair(b, y)[0][k]+rem+q[k]*e[k]) <= 100*cross+tol
            count += 1
    print("Mixed signed differences in both orders", count)


@lru_cache(None)
def P(z):
    return rho**z/(1+rho) if z >= 0 else 1-rho**(1-z)/(1+rho)


def density(z):
    return (1-rho)/(1+rho)*rho**abs(z)


def weights(u):
    # States outside [0,len(u)) are base on both ends.
    w = [tuple(abs(v) for v in pair(l, r)[0]) for l, r in zip([base]+u, u+[base])]
    Q = sum(x[1]*y[0]*P(i-j) for i, x in enumerate(w) for j, y in enumerate(w))
    nil = (zero, zero)
    loss = sum((x[0]+y[0])*(x[1]+y[1]) for x, y in zip([nil]+w, w+[nil]))
    def field(l, i):
        return 1+M*Q+K*sum(x[1-l]*P((2*l-1)*(i-m)) for m, x in enumerate(w))
    def interaction(l, i):
        return sum(x[1-l]*density(i-m) for m, x in enumerate(w))
    return Q, loss, field, interaction


@lru_cache(None)
def mass(x, h, s, eps):
    def primitive(z):
        return (abs(z)+eps*(-abs(z)/eps).exp())/2
    return primitive(x+h)-primitive(x+h-s)-primitive(x)+primitive(x-s)


def encounters():
    u = [state(i, j) for i, j in [(0, 4), (2, 4), (2, -1), (-3, 3), (1, 0), (-1, -2)]]
    z = [state(i, j) for i, j in [(2, 0), (0, -3), (-2, 2), (3, 1)]]
    count = 0
    for n in range(16):
        q, d, w, ell = weights(u)
        v = [update(a, b) for a, b in zip([base]+u, u+[base])]
        q1, _, w1, _ = weights(v)
        assert d > 0 and q1 <= q-d/10000
        _, _, other, _ = weights(z)
        for i in range(-1, len(u)+2):
            r = u[i] if 0 <= i < len(u) else base
            for j, b in enumerate(z):
                for k, a in enumerate(pair(r, b)[1]):
                    extra = other(k, j)-1
                    before = w(k, i)+extra
                    stay, move = w1(k, i)+extra, w1(k, i+1)+extra
                    assert 1 <= before <= 2 and 1 <= stay <= 2 and 1 <= move <= 2
                    for h, s in ((D(7), D(3)), (D(2).sqrt(), one)):
                        eps = 1000*(h+s)
                        f = mass(i*h-j*s, h, s, eps)
                        g = mass((i+1)*h-j*s, h, s, eps)
                        assert min(f, g) > 0
                        drift = (1-a)*f*(stay-before)+a*g*(move-before)
                        assert drift <= -K*gap/4*f*(ell(k, i)+d)+tol
                        count += 1
        u = v
    print("Weighted kernel shifts during 16 mixed updates", count)


def integration():
    # Compact step functions with signed weights and unrelated meshes.
    n = 0
    for h, s in ((D(7), D(3)), (one, D(3).sqrt()), (D(11).sqrt(), D(11).sqrt())):
        eps = 5*(h+s)
        def twice(x):
            return (abs(x)+eps*(-abs(x)/eps).exp())/2
        def primitive(x):
            # B integrates R once. The y-cell integral needs a second primitive.
            return (twice(x+h)-twice(x))/h-(twice(x)-twice(x-s))/s
        for j in range(-5, 6):
            cells = {-3: D(-2), -2: D(-2), 0: D(3), 1: D(-4), 2: D(1)}
            left = right = zero
            for i in range(-4, 5):
                x = i*h-j*s
                g = cells.get(i, zero)
                f = mass(x, h, s, eps)
                left += g*((mass(x+h, h, s, eps)-f)/h+(mass(x-s, h, s, eps)-f)/s)
                jump = g-cells.get(i-1, zero)
                right -= jump*(primitive(x)-primitive(x-s))
            assert abs(left-right) < tol
            n += 1
    print("Integrated spatial differences compared with jump formula", n)


if __name__ == "__main__":
    local()
    encounters()
    integration()
