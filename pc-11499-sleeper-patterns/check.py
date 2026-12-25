"""Finite exact checks for the response-table formula. No third-party modules."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import defaultdict
from random import Random

V = tuple(range(3))
powers = [tuple(c) for k in range(1,4) for c in combinations(V,k)]


def env(rng):
    # Killed three-site path. After three random arrows use a deterministic
    # leftward tail. This tests identities conditional on arrows, not the
    # probabilities of the conditioned arrow arrays in an infinite system.
    b = tuple(rng.randrange(3) for _ in V)
    arrows = tuple(tuple(i+rng.choice((-1, 1)) for j in range(3)) for i in V)
    bits = tuple(tuple([0]+[rng.randrange(2) for _ in range(40)]) for i in V)
    def arrow(i, j):
        return arrows[i][j] if j<3 else i-1
    return b, arrow, bits


def stabilize(b, arrow, bits, fixed=()):
    # Independently process individual particles. Sites in fixed are sinks.
    a = list(b)
    hold = [False]*len(a)
    u = [0]*len(a)
    while True:
        i = next((j for j in V if j not in fixed and a[j] and not hold[j]), None)
        if i is None:
            return tuple(a), tuple(u)
        if a[i] == 1 and bits[i][u[i]+1]:
            hold[i] = True
        else:
            dest = arrow(i, u[i])
            a[i] -= 1
            u[i] += 1
            if dest in V:
                a[dest] += 1
                hold[dest] = False


def sub(v):
    return product(*(range(j+1) for j in v))


def trial(e, D, p):
    b, arrow, bits = e

    def J(u):
        inputs = list(b)
        for i, t in zip(D, u):
            for j in range(t):
                y = arrow(i, j)
                if y in V:
                    inputs[y] += 1
        a, _ = stabilize(inputs, arrow, bits, D)
        return tuple(a[i] for i in D)

    t = (0,)*len(D)
    while True:
        v = J(t)
        if v == t:
            break
        assert all(x<=y for x, y in zip(t, v))
        t = v
    if sum(t)>11:
        return None
    edges = set()
    for u in sub(t):
        if u == t:
            continue
        j = J(u)
        if all(a<=c+1 for a, c in zip(j, u)):
            edge = frozenset((i, a) for i, a, c in zip(D, j, u) if a>c)
            assert edge
            edges.add(edge)
    for i, a in zip(D, t):
        if a:
            assert frozenset([(i,a)]) in edges
    minimal = [e for e in edges if not any(f<e for f in edges)]
    idx = [(i,j) for i,a in zip(D,t) for j in range(1,a+1)]
    prob = F(0)
    for val in product((0,1), repeat=len(idx)):
        B = [list(row) for row in bits]
        on = set()
        for (i,j), a in zip(idx,val):
            B[i][j] = a
            if a:
                on.add((i,j))
        mass, u = stabilize(b, arrow, B)
        assert all(u[i]<=z for i,z in zip(D,t))
        void = not any(mass[i] for i in D)
        assert void == (not any(edge<=on for edge in minimal))
        if void:
            prob += p**sum(val)*(1-p)**(len(idx)-sum(val))
    assert (1-p)**sum(t) <= prob <= (1-p)**sum(z>0 for z in t)
    return 2**len(idx), any(len(a)>1 for a in minimal), prob < (1-p)**sum(z>0 for z in t)


def orthant():
    # A joint sample space for three responses, with shared randomness.
    dist = defaultdict(F)
    for j in range(1, 7):
        for k in range(1, 7):
            dist[(j//2, k//2, (j+k)//2)] += F(1,36)
    def tail(u):
        return sum(w for t,w in dist.items() if all(i>=j for i,j in zip(t,u)))
    for t in sub((3,3,6)):
        assert dist.get(t,0) == sum((-1)**sum(b)*tail(tuple(x+y for x,y in zip(t,b)))
                                     for b in product((0,1), repeat=3))


def exact_interval(n, flags, reverse=False):
    # Marginalize iid Bernoulli(1/4) starts directly, count only no-exit
    # trajectories. The missing row mass after an exit denotes failure.
    entry = {}
    for b in product((0,1), repeat=n):
        entry[b,0] = F(3**(n-sum(b)),4**n)
    chain = {None:entry}
    todo = list(entry)
    while todo:
        key = todo.pop()
        if key in chain:
            continue
        row = chain[key] = defaultdict(F)
        b, mask = key
        sites = [i for i in range(n) if b[i]>0]
        if not sites:
            continue
        i = sites[-1 if reverse else 0]
        s = F(1,2) if b[i]==1 else F(0)
        z = list(b)
        if s:
            z[i] = -1
            row[tuple(z), mask] += s
        for v in (i-1,i+1):
            if 0<=v<n:
                z = list(b)
                z[i] -= 1
                z[v] = abs(z[v])+1
                new = mask | (1<<min(i,v)) if flags else 0
                row[tuple(z),new] += (1-s)/2
        todo.extend(row)
    for k in list(chain)[1:]:
        if not any(i>0 for i in k[0]):
            continue
        row = chain.pop(k)
        esc = 1-row.pop(k, F(0))
        for r in chain.values():
            if k in r:
                c = r.pop(k)/esc
                for key,w in row.items():
                    r[key] = r.get(key, F(0))+c*w
    return chain[None]


def interval_tests():
    # Compare crossing flags with independent no-exit subintervals
    # separated by arbitrary required cuts. In particular these tests
    # cover the no-internal-cut events by inclusion-exclusion.
    laws = {n:exact_interval(n, False, True) for n in (1,2,3)}
    count = 0
    for n in (1,2,3):
        assert laws[n][(0,)*n,0] == F(3,4)**n
        crossed = exact_interval(n, True)
        for mask in range(2**(n-1)):
            ends = [0]+[i+1 for i in range(n-1) if (mask>>i)&1]+[n]
            for word in product((-1,0), repeat=n):
                a = sum(w for (b,m),w in crossed.items() if not m&mask and b==word)
                expected = F(1)
                for i,j in zip(ends,ends[1:]):
                    expected *= laws[j-i].get((word[i:j],0),0)
                assert a==expected
                count += 1
    print("no-exit cut factorizations", count)


def main():
    interval_tests()
    rng = Random(5213607)
    cases = configs = multi = strict = 0
    for _ in range(120):
        e = env(rng)
        for D in powers:
            got = trial(e, D, F(2,5))
            if got is None:
                continue
            n, m, s = got
            cases += 1
            configs += n
            multi += m
            strict += s
    assert multi and strict
    print("conditional tables", cases, "bit assignments", configs,
          "multisite blockers", multi, "strict last-bit bounds", strict)
    orthant()
    print("112 joint orthant inversions passed")
    p = F(1,2)
    for d, R, z in [(1,9,F(1,1000)),(2,16,F(1,20000))]:
        volume = (2*R+1)**d
        # Bernoulli inequality gives a rational lower bound.
        lb = p*(1-(volume-1)*z)*(1-volume*z/p)
        ub = (1-p)**R*volume/p
        assert lb>p/2 and ub<p/4 and z<p and (1-(volume-1)*z)>0
        print("d", d, "R", R, "K", R+1, "mean", z,
              "lone probability / mean: Bernoulli >=", lb, "piles <=", ub)


if __name__ == "__main__":
    main()
