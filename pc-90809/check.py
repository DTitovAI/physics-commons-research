"""Rational diagnostics for the pair mixtures. Standard library only."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from collections import Counter
from math import prod

counts = Counter()
pairs = list(combinations(range(4), 2))


def triangle(s):
    # s is non-increasing. Compute moments, then realize them by atoms.
    c = s[3]
    h = (sum(s[:3])-c)/2
    x = [v-c for v in s[:3]]
    r = [h-v for v in s[:3]]
    assert min(x) > 0 and min(r) >= 0
    w = [c*c*r[i]**2*x[i]/prod(x) for i in range(3)]
    slack = c*c-sum(w)
    assert slack == 2*c*c*prod(r)/prod(x) >= 0
    w[0] += slack
    for i in range(3):
        j, k = sorted({0, 1, 2}-{i})
        v = w[i]+c*r[i]
        u = w[i]+s[j]*s[k]-c*s[i]
        assert u >= v >= w[i] >= 0 and u*w[i] >= v*v
        if w[i] > 0:
            yield (j, k), w[i]/v, v*v/w[i]
            u -= v*v/w[i]
        else:
            assert v == 0
        yield (j, k), Q(0), u


def combine(s, atoms, cost, tail=False):
    actual = {ij: Q(0) for ij in pairs}
    diag = [Q(0)]*4
    total = 0
    for high, t, q in atoms:
        assert 0 <= t <= 1 and q >= 0 and len(high) == 2
        u = [1 if i in high else t for i in range(4)]
        for i, j in pairs:
            actual[i, j] += q*u[i]*u[j]
        for i in range(4):
            diag[i] += q*t*u[i]
        total += q*(1+2*t)
    assert all(actual[i, j] == s[i]*s[j] for i, j in pairs)
    assert all(diag[i] <= s[i]**2 for i in range(4))
    if tail:
        assert diag[3] == s[3]**2
    assert total == cost


def four(a, b, c):
    s = (Q(1), a, b, c)
    target = a+b+max(c, a*b)
    gap = max(Q(0), min(c, a*b)-c*(a+b)/(1+c))
    if a+b >= 1+c:
        if c == b:
            counts["limiting triangle"] += 1
            assert a == 1 and gap == 0
        else:
            combine(s, triangle(s), target, True)
            counts["triangle"] += 1
    elif c*(a+b-a*b) >= a*b:
        if c == 0 or a == 1:
            counts["limiting star"] += 1
            assert gap == 0
        else:
            # Avoid the square root by scaling all reciprocal weights by abc.
            m = a*b*c
            u = (a*b, a*c, b*c, m)
            flipped = [(tuple(3-i for i in range(4) if i not in high), t, q/m)
                       for high, t, q in triangle(u)]
            combine(s, flipped, target)
            counts["star"] += 1
    else:
        x, y = (a-b*c)/(1-c*c), (b-a*c)/(1-c*c)
        z = c*(x+y)
        atoms = [((0, 1), c, x), ((0, 2), c, y),
                 ((0, 3), Q(0), c-z), ((1, 2), Q(0), a*b-z)]
        combine(s, atoms, target+gap)
        counts["middle"] += 1
    sig = min(Q(1), a*b/c) if c else Q(1)
    common = c*max(Q(0), sig+c-a-b)
    prior = c*(sig-a)*(sig-b)/(sig-c) if sig > c else 0
    assert 0 <= gap <= common <= prior and common <= sig*sig/16
    if common > 0:
        u = (a+b-c, a, b, c)
        assert u[0] < sig and b > c
        combine(u, triangle(u), u[0]*(a+b)+a*b, True)
        assert u[0]*(a+b)+a*b+(1-u[0])*(a+b+c) == target+common
        counts["star cut to exact triangle"] += 1
    assert gap <= a*b*(1-a)*(1-b)/(1+a*b) < Q(51, 1000)
    return gap


def main():
    for c, b, a in combinations_with_replacement([Q(j, 28) for j in range(29)], 3):
        four(a, b, c)
    print("Ordered grid on [0,1] in steps of 1/28:", dict(sorted(counts.items())))
    print("Tie at (1,1/2,1/2,1/4), gap:", four(Q(1, 2), Q(1, 2), Q(1, 4)))
    lo, hi = Q(45339, 100000), Q(45340, 100000)
    assert lo**3+2*lo < 1 < hi**3+2*hi
    assert hi**2*(1-lo)**2/(1+lo**2) < Q(51, 1000)
    print("Cubic bracket and uniform bound verified by rational arithmetic.")
    for j, k in combinations_with_replacement(range(1, 37), 2):
        t = Q(j, 37)
        for i in range(-36, k+1):
            h, mu = Q(i, 37), Q(k, 37)
            lam = t+(1-t)*mu
            assert (lam*h+t*t)/(lam+t*t*h) <= t+(1-t)*h
    print("Scalar compression checks passed.")


if __name__ == "__main__":
    main()
