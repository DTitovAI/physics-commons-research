"""Independent exact audit for the stationary three-sector certificate in this folder.

Python 3.10+, standard library. This narrowly scoped reader checks the proof
in coordinates X_k = i r_k and eliminates X X* instead of g g*. It does
not import the official program, a solver or any search code.
"""

import hashlib
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
Q = 1 << 128
ROOT = [math.isqrt(k * Q * Q) for k in [1, 2, 3, 6]]
ONE = (1, 0, 0, 0)


def real(a):
    if type(a) is int:
        return (a, 0, 0, 0)
    assert len(a) == 8 and all(type(x) is int for x in a) and not any(a[1::2])
    return tuple(a[::2])


def bracket(a):
    t = sum(z * v for z, v in zip(ROOT, a))
    return t + sum(min(v, 0) for v in a[1:]), t + sum(max(v, 0) for v in a[1:])


def multroot(a, k):
    z = [0] * 4
    for j, p in enumerate([1, 2, 3, 6]):
        z[j ^ (k - 1)] = a[j] * math.gcd(p, k)
    return z


def phase(m):
    return sum(1 if i % 2 == 0 else -1 for i in m if i in (2, 3, 6, 7, 10, 11)) % 4


def conj(m):
    return tuple(sorted(i ^ 1 for i in m))


def add(poly, m, a, w):
    t = poly[m]
    t[0] += a[0] * w
    if a[1] or a[2] or a[3]:
        for i in range(1, 4):
            t[i] += a[i] * w


def new():
    return defaultdict(lambda: [0, 0, 0, 0])


def norm(poly, i, partner):
    out = new()
    for m, a in poly.items():
        if not any(a):
            continue
        k = min(m.count(i), m.count(i + 1))
        w = list(m)
        for _ in range(k):
            w.remove(i)
            w.remove(i + 1)
        if partner is None:
            add(out, tuple(w), a, 1)
        else:
            for j in range(k + 1):
                p = tuple(sorted(w + [partner, partner + 1] * j))
                add(out, p, a, (-1) ** j * math.comb(k, j))
    return out


def main(path):
    data = Path(path).read_bytes()
    sub = json.loads(data)
    assert sub["kind"] == "exposure_certificate"
    assert not sub.get("invariants") and not sub["interfaces"]
    assert sub["knots"] == [[0, 1], [4, 1]]
    (cell,) = sub["cells"]
    assert not cell["terminal"]
    (group,) = cell["drift"]
    assert not group.get("squares") and group["guard"] == 0
    blocks = group["grams"]
    B = Fraction(*sub["bound"])
    assert 0 < B <= 4
    st = cell["storage"]
    D = math.lcm(8, 2 * st["den"], *(g["den"] for g in blocks))
    poly = new()
    for i, w in [(2, 3), (6, 3), (10, 1)]:
        add(poly, (i, i + 1), ONE, w * (D // 8))
    terms = {tuple(m): real(a) for m, a in st["terms"]}
    assert len(terms) == len(st["terms"])
    jump = 0
    for m, a in terms.items():
        assert all(0 <= i < 12 for i in m) and tuple(sorted(m)) == m
        assert phase(m) == 0 and terms[conj(m)] == a
        if not any(i % 4 >= 2 for i in m):
            assert not any(a[1:])
            assert sum((i // 4 + 1) * (-1) ** (i % 2) for i in m) == 0
            jump += ((-1) ** sum(i // 4 == 1 for i in m) - 1) * a[0]
        for j, i in enumerate(m):
            # Xdot = sqrt(k) u g/2 and gdot = -sqrt(k) conj(u) X/2.
            g = i % 4 < 2
            ctrl = (13, 12, 12, 13)[i % 4]
            n = tuple(sorted(m[:j] + m[j + 1 :] + (i ^ 2, ctrl)))
            add(
                poly,
                n,
                multroot(a, i // 4 + 1),
                (1 if g else -1) * (D // (2 * st["den"])),
            )
    assert Fraction(jump, st["den"]) == B
    mindom = None
    for g in blocks:
        den = g["den"]
        t = g["factor"]["den"]
        assert den > 0 and t > 0
        V = [tuple(m) for m, h in g["basis"]]
        n = len(V)
        assert n == len(g["lower"]) == len(g["factor"]["lower"])
        assert all(
            all(0 <= i <= 13 for i in m) and h == phase(m) for m, h in g["basis"]
        )
        marg = [0] * n
        L = g["factor"]["lower"]
        for i, (a, row) in enumerate(zip(V, g["lower"])):
            assert len(row) == len(L[i]) == i + 1
            ac = conj(a)
            for j, q in enumerate(row):
                b = V[j]
                v = real(q)
                lo, hi = bracket(v)
                fact = sum(x * y for x, y in zip(L[i], L[j])) * den * Q
                if i == j:
                    marg[i] += lo * t * t - fact
                else:
                    radius = max(abs(lo * t * t - fact), abs(hi * t * t - fact))
                    marg[i] -= radius
                    marg[j] -= radius
                term = tuple(sorted(ac + b))
                add(poly, term, v, -(D // den))
                if i != j:
                    add(poly, conj(term), v, -(D // den))
        assert min(marg) > 0
        z = Fraction(min(marg), den * Q * t * t)
        mindom = min(z, mindom) if mindom is not None else z
    # An independent normal form, using the complementary coordinates.
    for i, h in [(12, None), (10, 8), (6, 4), (2, 0)]:
        poly = norm(poly, i, h)
    assert not any(any(v) for v in poly.values())
    print("SHA256", hashlib.sha256(data).hexdigest())
    print("Storage terms", len(terms), "max degree", max(map(len, terms)))
    print("Blocks", len(blocks), "largest", max(len(b["basis"]) for b in blocks))
    print("Minimum certified row margin (lower enclosure)", mindom)
    print("Exact drift identity and endpoint jump verified", B)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "submission/certificate.json")
