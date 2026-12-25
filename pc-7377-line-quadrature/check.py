"""Finite line identities with exact arithmetic. Python 3.9+, standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from random import Random

rho = Q(3, 5)


def groups(b):
    # Pool overlapping intervals. We independently check lengths, first
    # moments, disjointness and nonnegative potentials on every piece.
    out = []
    for x in sorted(b):
        if not b[x]:
            continue
        m, J = b[x], x*b[x]
        while True:
            a, z = (Q(J, m)+s*Q(m, 2)/rho for s in (-1, 1))
            if not out or out[-1][1] <= a:
                out.append((a, z, m, J))
                break
            _, _, t, H = out.pop()
            m, J = m+t, J+H
    return out


def comparison(b):
    regions = groups(b)
    for a, z, m, J in regions:
        assert sum(b[i] for i in b if a < i < z) == m == rho*(z-a)
        assert sum(i*b[i] for i in b if a < i < z) == J == rho*(z*z-a*a)/2
        cuts = [a]+[i for i in sorted(b) if a < i < z and b[i]]+[z]
        def pot(x):
            return rho*(x-a)**2-2*sum(b[i]*(x-i) for i in b if a < i < x)
        assert pot(a) == pot(z) == 0
        for l, h in zip(cuts, cuts[1:]):
            root = a+sum(b[i] for i in b if a < i <= l)/rho
            assert min(pot(l), pot(h), pot(min(max(root, l), h))) >= 0
    assert sum(m for _, _, m, _ in regions) == sum(b.values())

    def potential(x):
        return sum(rho*((x-a)**2-(x-z)**2*(x > z)) for a,z,_,_ in regions if x > a
                   )-2*sum(b[i]*(x-i) for i in b if x > i)

    def integrated_tent(x):
        if x < -1:
            return Q(0)
        if x < 0:
            return (1+x)**2/2
        if x < 1:
            return 1-(1-x)**2/2
        return Q(1)

    def r(x):
        return rho*sum(integrated_tent(z-x)-integrated_tent(a-x)
                       for a,z,_,_ in regions)
    return potential, r


def bits(seed, field, x, j):
    # Pseudorandom realization for testing the identities only.
    return Random(str((seed, field, x, j))).getrandbits(1)


def stabilize(b, seed, suppressed=()):
    inp, u, d = b.copy(), Counter(), Counter()
    for _ in range(50000):
        moved = False
        new = Counter()
        for x in sorted(inp):
            t = inp[x]
            goal = t-int(x not in suppressed and bits(seed, 0, x, t))
            assert goal >= u[x]
            while u[x] < goal:
                u[x] += 1
                sign = 2*bits(seed, 1, x, u[x])-1
                d[x] += sign
                new[x+sign] += 1
                moved = True
        if not moved:
            return u, inp-u, d, inp
        inp.update(new)
    raise AssertionError('test round limit reached')


def verify(b, seed):
    v, r = comparison(b)
    u, s, d, arrivals = stabilize(b, seed)
    assert sum(b.values()) == sum(s.values()) and max(s.values()) <= 1
    empty = [x for x in arrivals if arrivals[x] and not s[x]]
    if empty:
        forced, _, _, _ = stabilize(b, seed, empty)
        assert u == forced
        assert all(u[x] > 0 and bits(seed, 0, x, forced[x]) == 0 for x in empty)
    M = max(5+max(abs(x) for x in arrivals), 10+4*sum(b.values()))
    D, w, f, g = 0, {}, 0, 0
    for i in range(-M, M+1):
        f += b[i]-s[i]
        assert u[i+1]-u[i] == -2*f+d[i]+d[i+1]
        assert v(i-1)-2*v(i)+v(i+1) == 2*(r(i)-b[i])
        assert 0 <= r(i) <= rho
        w[i] = u[i]-D-v(i)
        g += s[i]-r(i)
        D += d[i]+d[i+1]
        assert u[i+1]-D-v(i+1)-w[i] == 2*g
    assert f == g == 0
    assert all(w[i-1]-2*w[i]+w[i+1] == 2*(s[i]-r(i)) for i in range(1-M, M))
    return len(empty)


def excursion_test():
    count = 0
    for inner in product(range(-3, 4), repeat=5):
        w = (0,)+inner+(0,)
        B = 0
        for sign in (-1, 1):
            for i in range(1, 6):
                for j in range(i, 6):
                    if sign*w[j] <= 1:
                        break
                    B = max(B, sign*(w[i]-w[i-1]-w[j+1]+w[j]))
        assert max(map(abs, w)) <= 1+len(w)*B
        count += 1
    return count


if __name__ == '__main__':
    assert __debug__
    # A single rightward jump 0 -> 1 followed by sleep has u_1-u_0=-1,
    # f_0=d_0=1, d_1=0. Omitting either term changes the answer.
    assert -1 == -2*1+1 and -1 != -2*1 and -1 != -1*1+1
    v, r = comparison(Counter({0:1}))
    assert v(0) == 1/(4*rho) and r(0) != rho
    assert v(-1)-2*v(0)+v(1) != 2*(rho-1)
    vacant, count = 0, 0
    for values in product(range(3), repeat=4):
        if not any(values):
            continue
        b = Counter({i:t for i,t in zip((-4,-2,1,4), values) if t})
        for seed in range(2):
            vacant += verify(b, seed)
            count += 1
    print('Exact potential, current, tent and cumulative identities:', count, 'paths.')
    print('Necessary last-bit checks at visited vacant sites:', vacant)
    print('Signed excursion arrays checked:', excursion_test())
    print('Rational reference density 3/5 is illustrative. No asymptotic claim is simulated.')
