"""Exact regression tests for Section 6. Run with Python 3 and assertions enabled."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def derivative(p):
    return [j * p[j] for j in range(1, len(p))]


def value(p, x):
    v = Q(0)
    for c in reversed(p):
        v = x * v + c
    return v


def remainder(p, q):
    p = p.copy()
    while len(p) >= len(q):
        k = len(p) - len(q)
        c = p[-1] / q[-1]
        for j, b in enumerate(q):
            p[k+j] -= c * b
        trim(p)
    return p


def count(p, left, right):
    # Distinct real roots by Sturm variations. None denotes the infinite endpoint.
    # Finite endpoints are charge sites, so the cleared polynomial is nonzero there.
    assert p and all(x is None or value(p, x) for x in (left, right))
    seq = [p]
    q = derivative(p)
    while q:
        rest = remainder(seq[-1], q)
        seq.append(q)
        q = [-b for b in rest]

    def variations(x, direction):
        vals = [value(g, x) if x is not None else g[-1] * direction**(len(g)-1)
                for g in seq]
        signs = [v > 0 for v in vals if v]
        return sum(i != j for i, j in zip(signs, signs[1:]))
    return variations(left, -1) - variations(right, 1)


def field(x, sites, charges):
    return sum(q * (x-s) / abs(x-s)**3 for s, q in zip(sites, charges))


def roots(a, charges):
    # Form the field directly from the three signed contributions on each interval.
    sites = (Q(0), a, Q(1))
    edges = (None,) + sites + (None,)
    samples = (Q(-1), a/2, (a+1)/2, Q(2))
    result = []
    for i, x in enumerate(samples):
        p = [Q(0)] * 5
        for j, (s, q) in enumerate(zip(sites, charges)):
            u, v = (w for w in sites if w != s)
            # (X-u)^2 (X-v)^2 in increasing powers
            d, e = u+v, u*v
            term = (e*e, -2*d*e, d*d+2*e, -2*d, Q(1))
            sign = 1 if x > s else -1
            for k, b in enumerate(term):
                p[k] += sign * q * b
        factor = (x * (x-a) * (x-1))**2
        assert value(p, x) == field(x, sites, charges) * factor
        result.append(count(trim(p), edges[i], edges[i+1]))
    return tuple(result)


# Parameters supplied in the maintainer's comment on Physics Commons issue 5178.
a = Q(9, 10)
charges = (Q(1, 100), Q(-1, 2), Q(1))
sample = [field(x, (Q(0), a, Q(1)), charges) for x in (Q(1, 10), Q(1, 2), Q(4, 5))]
assert sample == [Q(1417, 2592), Q(-167, 200), Q(1601, 64)]
assert roots(a, charges) == (0, 2, 0, 0)
assert roots(1-a, charges[::-1]) == (0, 0, 2, 0)
print("Maintainer example, field samples", *(str(s) for s in sample))
print("Counts from left to right", roots(a, charges), "and reflection", roots(1-a, charges[::-1]))

# Tangency at x=1/2. The field and first derivative vanish, the second does not.
a, x = Q(3, 4), Q(1, 2)
assert field(x, (Q(0), a, Q(1)), (2, -1, 6)) == 0
assert -4/x**3 + 2/(a-x)**3 - 12/(1-x)**3 == 0
assert 12/x**4 + 6/(a-x)**4 - 36/(1-x)**4 > 0
assert roots(a, (2, -1, 6)) == (0, 1, 0, 0)
print("Double zero at 1/2 counted once")

magnitudes = (Q(1, 100), Q(1, 2), Q(1), Q(2))
positions = (Q(1, 10), Q(1, 4), Q(1, 2), Q(3, 4), Q(9, 10))
cases = 0
for a in positions:
    for A, C, B in product(magnitudes, repeat=3):
        for middle, right in product((-1, 1), repeat=2):
            r = roots(a, (A, middle*C, right*B))
            assert all(n >= 0 for n in r) and sum(r) <= 2
            l, u, v, h = r
            if middle == right == 1:
                assert r == (0, 1, 1, 0)
            elif middle == -1 and right == 1:
                assert u*v == 0 and (l+h)*(u+v) == 0
            else:
                assert l+h <= 1 and u+v <= 1
            cases += 1
print("Exact grid", cases, "configurations, at most two distinct axial zeros in every case")
