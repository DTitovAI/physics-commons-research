"""Exact checks of the finite parts of the cut construction. No dependencies."""
from fractions import Fraction
from itertools import product

# A monomial unitary maps basis j to i**phase[j] times basis target[j].
def ident(n):
    return tuple((j, 0) for j in range(n))


def mul(*ops):
    v = ident(len(ops[0]))
    for a in reversed(ops):
        v = tuple((a[j][0], (a[j][1] + p) % 4) for j, p in v)
    return v


def adj(a):
    v = [None] * len(a)
    for j, (l, p) in enumerate(a):
        v[l] = (j, -p % 4)
    return tuple(v)


def kron(a, b):
    return tuple((i * len(b) + j, (p + q) % 4) for i, p in a for j, q in b)


def factor(u):
    # Fix the right factor's first phase to zero. Check every entry.
    a = tuple((j // 2, p) for j, p in u[::2])
    b = tuple((j % 2, (p - u[0][1]) % 4) for j, p in u[:2])
    assert kron(a, b) == u
    return a, b


def phase(u):
    p = u[0][1]
    assert all((i, p) == w for i, w in enumerate(u))
    return p


I, X, Z, P = ident(2), ((1, 0), (0, 0)), ((0, 0), (1, 2)), ((0, 0), (1, 1))
S = tuple(((j % 2) * 2 + j // 2, 0) for j in range(4))


def run(kind):
    pauli = kind == "site"
    time_reversal = kind == "Kramers"
    G = range(8 if pauli else 4)

    def semisign(g):
        return -1 if time_reversal and g % 2 else 1

    def coeff(g, arr):
        return tuple((i, (p*semisign(g)) % 4) for i, p in arr)

    def times(g, h):
        return (g ^ h) if pauli or time_reversal else (g + h) % 4

    def reverse(g):
        return g // 4 if pauli else (g // 2 if time_reversal else g % 2)

    def rep(g):
        if pauli:
            return mul(X if g & 1 else I, Z if g & 2 else I)
        if time_reversal:
            return mul(X, Z) if g & 1 else I
        return mul(I, *([P] * g))

    A = {g: kron(I, rep(g)) for g in G}
    for g, h in product(G, repeat=2):
        phase(mul(A[g], coeff(g, A[h]), adj(A[times(g, h)])))

    def compute(gauged):
        # The inert site is left. The physical site is right. Mirrored tails
        # have identical actions and contribute identities to the defects.
        w, v, bet, u = {}, {}, {}, {}
        for g in G:
            left = mul(X if g % 3 == 1 else I, P if g % 2 else I)
            right = mul(P if g % 3 else I, Z if g % 4 == 2 else I)
            v[g] = (left, right) if gauged else (I, I)
            w[g] = mul(kron(*v[g]), S if reverse(g) else ident(4))
            bet[g] = mul(w[g], A[g])

        def act(g, pair):
            return mul(bet[g], coeff(g, kron(*pair)), adj(bet[g]))

        for g, h in product(G, repeat=2):
            val = mul(w[g], A[g], coeff(g, w[h]), adj(A[g]), adj(w[times(g, h)]))
            u[g, h] = factor(val)
        F = {}
        for g, h, k in product(G, repeat=3):
            a, b = u[g, h], u[times(g, h), k]
            phased = []
            for s in (0, 1):
                tmp = [I, I]
                j = s ^ reverse(g)
                tmp[j] = u[h, k][j]
                pair = [I, I]
                pair[s] = mul(u[g, times(h, k)][s], adj(b[s]), adj(a[s]))
                phased.append(phase(mul(act(g, tmp), kron(*pair))))
            assert sum(phased) % 4 == 0
            F[g, h, k] = phased[1]
        for g, h, k, l in product(G, repeat=4):
            err = (semisign(g)*(-1)**reverse(g) * F[h, k, l] - F[times(g, h), k, l]
                   + F[g, times(h, k), l] - F[g, h, times(k, l)] + F[g, h, k])
            assert err % 4 == 0
        return F, u, v, bet

    F, u, _, bet = compute(False)
    G2, u2, v, _ = compute(True)
    # Independently recover the phase relating the two choices of factors.
    z = {}
    for g, h in product(G, repeat=2):
        tmp = [I, I]
        tmp[1 ^ reverse(g)] = v[h][1 ^ reverse(g)]
        predicted = mul(kron(I, v[g][1]), bet[g], coeff(g, kron(*tmp)), adj(bet[g]),
                        kron(I, mul(u[g, h][1], adj(v[times(g, h)][1]))))
        z[g, h] = phase(mul(kron(I, u2[g, h][1]), adj(predicted)))
    for g, h, k in product(G, repeat=3):
        dz = (semisign(g)*(-1)**reverse(g)*z[h, k]+z[g, times(h, k)]
              -z[times(g, h), k]-z[g, h])
        assert (G2[g, h, k] - F[g, h, k] - dz) % 4 == 0
    if pauli:
        for g, h in product(range(4), repeat=2):
            assert F[g, h, 4] == 2*((g >> 1) & (h & 1))
            assert F[4, g, h] == F[g, 4, h] == 0
            assert all(F[g, h, k] == 0 for k in range(4))
        assert (F[1, 2, 4]-F[2, 1, 4]) % 4 == 2
    elif time_reversal:
        assert F[1, 1, 2] == 2 and F[2, 1, 1] == F[1, 2, 1] == 0
    else:
        assert all(times(g, g) == 2 for g in G if reverse(g))
    print(f"{kind}: {len(G)**3} triples per gauge, {len(G)**4} cocycle checks per gauge, "
          f"{len(G)**3} gauge changes verified")


def test_sizes():
    count = 0
    for a, b, p, q in product(range(1, 9), repeat=4):
        r, t = Fraction(b, a), Fraction(p, q)
        # Achieve equal total ancillary size by padding each of the
        # balances (a,b) and (a*q^2,b*p^2) on both sides as necessary.
        assert r * t**2 * Fraction(a*q*q, b*p*p) == 1
        assert (a*p*q)*(b*p*q) == (a*q*q)*(b*p*p)
        assert t * Fraction(a*q*q, a*p*q) == 1
        count += 1
    print(f"rational cut and stabilization identities: {count} cases")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    run("site")
    run("nonsplit Z4")
    run("Kramers")
    test_sizes()
    print("Pauli central commutator = -1; all finite checks passed.")
