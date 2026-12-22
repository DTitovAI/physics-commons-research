"""Validated five-parameter shooting certificate. Requires python-flint 0.9.0."""

from pathlib import Path
from flint import arb as A, arb_series as T, ctx

ctx.prec = 160
ctx.cap = 16
q = A(1) / 5
one = A(1)
U0 = A("0.793623509406293")
C0 = A("428.87744868762")
S0 = A("-0.008373155897556134")
rad = [A("3e-8"), A("5e-5"), A("4e-9")]
Q = 5
G = [
    list(map(A, l.split()))
    for l in Path(__file__).with_name("graph.txt").read_text().splitlines()
]
g = G[:9]
p = G[9:18]
g1 = G[18:27]
p1 = G[27:]
assert len(G) == 36 and all(len(l) == 9 for l in G)
eps, eps2 = A("2e-11"), A("2e-12")
r = A("0.009")
kap = A(1) / 2


def ev(L, X, h, der=False):
    return sum(
        z * (i * X ** (i - 1) if der else X**i) * h**j
        for i, row in enumerate(L)
        if i or not der
        for j, z in enumerate(row)
        if not z.is_zero()
    )


def sym(r):
    return A(0, r.upper())


def norm(x):
    return abs(x).upper()


def lin(u, v, y, b, x, outer, der=False):
    w = y - b * u + 2 * q * v if outer else y
    di = 1 / (2 - w / 2)
    u0 = 3 - u - v + w
    v0 = u - 1 + w
    a = u * u0
    c = v * v0
    z = y if outer else w + b * u - 2 * q * v
    K = x / (b * u)
    e = K * z + w * (v - 1 - w / 2)
    if outer:
        e += b * a - 2 * q * c
    F = [a * di, c * di, e * di]
    if not der:
        return F
    cols = []
    for i in range(4):
        du, dv, dy, db = [int(i == j) for j in range(4)]
        dw = dy - b * du - u * db + 2 * q * dv if outer else dy
        dz = dy if outer else dy + b * du + u * db - 2 * q * dv
        da = u0 * du + u * (-du - dv + dw)
        dc = v0 * dv + v * (du + dw)
        de = K * (dz - z * (db / b + du / u)) + dw * (v - 1 - w) + w * dv
        if outer:
            de += b * da + db * a - 2 * q * dc
        cols.append([(t + f * dw / 2) * di for t, f in zip([da, dc, de], F)])
    return list(map(list, zip(*cols)))


def series(st, b, x, h, outer):
    # solve in t0+h*t, formal Taylor iteration
    S = [T([z]) for z in st]
    F0 = S[:]
    for _ in range(ctx.cap - 1):
        V = lin(*S, b, x, outer)
        S = [z + d.integral() * h for z, d in zip(F0, V)]
    return S


def feval(f):
    return sum((f[i] for i in range(ctx.cap - 1)), A(0))


def multi(y):
    return sum(map(norm, y), A(0))


def march(Y, H, E, start, finish, outer):
    b0 = q + 3 * q / U0
    bb = q + 3 * q / (U0 + sym(rad[0]))
    db = -3 * q / (U0 + sym(rad[0])) ** 2 * rad[0]
    theta = [db, A(0), A(0)]
    I = A(0)
    step = 1 if start < finish else -1
    steps = 0
    for seg in range(start, finish, step):
        base = seg + max(0, step)
        N = 22 if not outer else {5: 629, 4: 254, 3: 116, 2: 65, 1: 46}[base]
        steps += N
        h = A(step) / N
        for kk in range(N):
            t = A(seg) + kk * h
            x = T([t, h]).exp()
            it = t + h * A(0.5, 0.5)
            ix = it.exp()
            box = [z + sym(multi(r) + e) for z, r, e in zip(Y, H, E)]
            k0 = lin(*box, bb, ix, outer)
            scale = [norm(h * c) * 2 + A("1e-33") for c in k0]
            for retry in range(10):
                tube = [u + sym(s) for u, s in zip(box, scale)]
                rhs = lin(*tube, bb, ix, outer)
                if all(norm(h * d) < s for d, s in zip(rhs, scale)):
                    break
                scale = [max(norm(h * d) * A("1.25"), s) for d, s in zip(rhs, scale)]
            else:
                raise ValueError("tube", t, box, tube)
            u, v, z = tube
            w = z - bb * u + 2 * q * v if outer else z
            if not (u > 0 and v > w and w > 0 and w < 1):
                raise ValueError("sign", t, u, v, w, Y, H, E)

            st = series(Y, b0, x, h, outer)
            mid = list(map(feval, st))
            remainder = series(tube, bb, T([it, h]).exp(), h, outer)
            err = [norm(y[ctx.cap - 1]) for y in remainder]
            # Formal coefficients at all initial values and the integral remainder.
            F = series(box, bb, x, h, outer)

            def ratio(L):
                w = L[2] - bb * L[0] + 2 * q * L[1] if outer else L[2]
                return w / (2 - w / 2)

            a1 = ratio(F)
            a2 = ratio(remainder)
            I += h * (sum(a1[i] / (i + 1) for i in range(4)) + a2[4] / 5)
            # First variations of the degree-14 polynomial only.
            D = lin(*F, bb, x, outer, True)
            R = [[T([i == j and 1 or 0]) for j in range(4)] for i in range(3)]
            L = [[T([i == j and 1 or 0]) for j in range(4)] for i in range(3)]
            for _ in range(ctx.cap - 2):
                R = [
                    [
                        L[i][j]
                        + (
                            d[0] * R[0][j]
                            + d[1] * R[1][j]
                            + d[2] * R[2][j]
                            + (d[3] if j == 3 else 0)
                        ).integral()
                        * h
                        for j in range(4)
                    ]
                    for i, d in enumerate(D)
                ]
            M = [[feval(z) for z in row] for row in R]
            # Keep the three correlated directions. Charge every lost radius to E.
            Hn = [
                [sum(a * b for a, b in zip(row, c)) for c in zip(*(H + [theta]))]
                for row in M
            ]
            E = [
                (
                    a
                    + z.rad()
                    + sum(norm(x) * e for x, e in zip(row, E))
                    + sum(c.rad() for c in r)
                ).upper()
                for a, z, row, r in zip(err, mid, M, Hn)
            ]
            H = [[z.mid() for z in r] for r in Hn]
            Y = [z.mid() for z in mid]
    print("ray:", start, "steps", steps, "sign test OK")
    return Y, H, E, I


def center():
    x = A(-36).exp()
    return march(
        [A(3), C0 * x / 3, x / 3],
        [[A(0)] * 3, [A(0), rad[1] * x / 3, A(0)], [A(0)] * 3],
        [150 * x, 20000 * x * x, 100 * x * x],
        -36,
        0,
        False,
    )


def tail():
    h = A(-Q).exp()
    Y = [U0 + S0, 4 - 2 * U0 + ev(g, S0, h), ev(p, S0, h)]
    X = S0 + sym(rad[2])

    def part(l, m):
        return rad[2] * (ev(l, X, h, True) + sym(rad[0]) * ev(m, X, h, True))

    H = [
        [rad[0], A(0), rad[2]],
        [(-2 + ev(g1, X, h)) * rad[0], A(0), part(g, g1)],
        [ev(p1, X, h) * rad[0], A(0), part(p, p1)],
    ]
    return march(Y, H, [A(0), eps, eps2], Q, 0, True)


def match():
    from flint import arb_mat

    y, H, E, I = center()
    a, K, F, J = tail()
    b0 = q + 3 * q / U0
    b = q + 3 * q / (U0 + sym(rad[0]))
    d = -3 * q / (U0 + sym(rad[0])) ** 2 * rad[0]
    u = y[0] + sym(multi(H[0]) + E[0])
    y[2] += b0 * y[0] - 2 * q * y[1]
    H[2] = [
        z + b * x - 2 * q * v + e * u for z, x, v, e in zip(H[2], H[0], H[1], [d, 0, 0])
    ]
    E[2] += norm(b) * E[0] + 2 * q * E[1]
    M = arb_mat([[x - y for x, y in zip(h, k)] for h, k in zip(H, K)])
    m = arb_mat([[x - y] for x, y in zip(y, a)])
    P = M.inv()
    R = P * M
    res = P * m
    e = [x + y for x, y in zip(E, F)]
    assert all(x < A("3e-10") for x in e)
    assert all(norm(m[i, 0]) < A("5e-13") for i in range(3))
    print("matching mismatch < 5e-13 at nominal data, affine errors < 3e-10")
    for i in range(3):
        c = norm(res[i, 0]) + sum(
            norm(R[i, j] - int(i == j)) + norm(P[i, j]) * e[j] for j in range(3)
        )
        assert c < A("0.006")
        print("preconditioned error", i, "< 0.006")

    return I, J


class Poly(dict):
    def __add__(self, o):
        z = Poly(self)
        for k, c in aspoly(o).items():
            z[k] = z.get(k, 0) + c
        return z

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return -self + o

    def __mul__(self, o):
        z = Poly()
        for (i, j, k), c in self.items():
            for (a, b, d), x in aspoly(o).items():
                n = i + a, j + b, k + d
                z[n] = z.get(n, 0) + c * x
        return z

    __rmul__ = __mul__

    def dx(self):
        return Poly({(i - 1, j, k): x * i for (i, j, k), x in self.items() if i})

    def hh(self):
        return Poly({(i, j, k): x * j for (i, j, k), x in self.items() if j})

    def bound(self, decay=False):
        if decay:
            assert all(i + j or A(c).is_zero() for (i, j, k), c in self.items())
        h = A(-Q).exp()
        return sum(
            (norm(A(x)) * r**i * h**j * rad[0] ** k for (i, j, k), x in self.items()),
            A(0),
        ).upper()


def aspoly(o):
    return o if isinstance(o, Poly) else Poly({(0, 0, 0): o})


def graph(l, m):
    return Poly(
        {
            (i, j, k): x
            for k, L in enumerate([l, m])
            for i, row in enumerate(L)
            for j, x in enumerate(row)
            if not x.is_zero()
        }
    )


def halo():
    X = Poly({(1, 0, 0): one})
    h = Poly({(0, 1, 0): one})
    T0 = Poly({(0, 0, 1): one})
    G = graph(g, g1)
    Z = graph(p, p1)
    U = T0 + U0
    V = 4 - U * 2
    W = 1 - U
    b = T0 * (-3 * q / (U0 * (U0 + sym(rad[0])))) + (q + 3 * q / U0)
    u = U + X
    v = V + G
    d = G * (2 * q) - X * b + Z
    w = W + d
    D = 2 - w * A(".5")
    a = u * (-X - G + d)
    c = v * (X + d)
    E = c - G.dx() * a + D * G.hh()
    F = Z + h * b * u * (
        w * (v - 1 - w * A(".5")) + b * a - c * (2 * q) - Z.dx() * a + D * Z.hh()
    )
    ce = E.bound(True)
    cf = F.bound(True)
    ca = (a + X * A("1.53")).bound(True)
    assert ca < A(".002") and ce < A("1.5e-13") and cf < A("4.8e-13")
    print("halo defects < 0.002, 1.5e-13, 4.8e-13")
    U = U0 + sym(rad[0])
    b = q + 3 * q / U
    u = U + sym(r)
    v = 4 - 2 * U + sym(G.bound(True) + eps)
    dw = d.bound(True) + 2 * q * eps + eps2
    w = 1 - U + sym(dw)
    D = 2 - w / 2
    assert u > 0 and v > w and w > 0 and w < 1

    def jac(dv, dz):
        dw = 2 * q * dv + dz
        da = u * (dw - dv)
        dc = dv * (u - 1 + w) + v * dw
        dD = -dw / 2
        de = dc - sym(G.dx().bound()) * da + dD * sym(G.hh().bound())
        df = dz + A(0.5, 0.5) * A(-Q).exp() * b * u * (
            (v - 1 - w) * dw
            + w * dv
            + b * da
            - 2 * q * dc
            - sym(Z.dx().bound()) * da
            + dD * sym(Z.hh().bound())
        )
        return norm(da), de, df

    ae, ee, fe = jac(1, 0)
    az, ez, fz = jac(0, 1)
    assert dw < A("0.0098") and norm(S0) + rad[2] < r
    assert (A("1.53") - kap * D) * r - ca - ae * eps - az * eps2 > A("0.003")
    assert (ee + kap * D) * eps - ce - norm(ez) * eps2 > A("1e-11")
    assert fz * eps2 - cf - norm(fe) * eps > A("1.4e-12")
    print("strict halo margins > 0.003, 1e-11, 1.4e-12")
    # Integrate off the linear part of the last tail integral.
    DI = 2 - (1 - U) / 2
    aX = a[1, 0, 0]
    ax = a[0, 1, 0]
    l = 2 * d[1, 0, 0] / (DI * aX)
    m = (2 * d[0, 1, 0] / DI - l * ax) / DI
    pol = d * (2 / DI) - a * l - h * (2 - (1 - (T0 + U0) + d) * A(".5")) * m
    d0 = 2 * q * eps + eps2
    rem = (
        pol.bound(True)
        + 2 * d0 / DI
        + norm(l) * (ae * eps + az * eps2)
        + norm(m) * A(-Q).exp() * d0 / 2
    ) / (D * kap)
    j = -l * (S0 + sym(rad[2])) + m * A(-Q).exp() + sym(rem.upper())
    assert rem < A(".00015")
    print("tail integral linearization error < 0.00015")
    return j


def certify():
    if not __debug__:
        raise RuntimeError("Assertions required")
    j = halo()
    assert norm(j) < A(".011")
    U = U0 + sym(rad[0])
    C = C0 + sym(rad[1])
    W = 1 - U
    D = 2 - W / 2
    assert A("2.20637646") < 3 - U < A("2.20637653")
    assert A("0.00233166") < 1 / C < A("0.00233168")
    I, J = match()
    I0 = I - J - Q * W / D + j + sym(A(-36).exp())
    amp = ((U * (4 - 2 * U)).log() + W / 2 * C.log() - D / 2 * I0).exp()
    assert A(".15405") < I < A(".15406") and A("-.58682") < J < A("-.5868")
    assert A("2.952") < amp < A("2.955")
    print("2.20637646 < alpha < 2.20637653")
    print("0.00233166 < c1 < 0.00233168")
    print("2.952 < amplitude < 2.955")
    print("finite checks passed")


if __name__ == "__main__":
    certify()
