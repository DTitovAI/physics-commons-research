"""Exact finite analogues of the root bracket and the half-window estimate.
Signed samples on a box with nearest-neighbor connectivity, zero sites removed.
Window distance is the ambient l-infinity distance. No Gaussian or PDE claim.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random


def distance(x, y):
    return max(abs(a-b) for a, b in zip(x, y))


def components(vertices, edges):
    pool = set(vertices)
    while pool:
        start = pool.pop()
        todo = [start]
        piece = {start}
        while todo:
            for y in edges[todo.pop()]:
                if y in pool:
                    pool.remove(y)
                    todo.append(y)
                    piece.add(y)
        yield piece


def width(piece):
    return max(max(xs)-min(xs) for xs in zip(*piece))


def audit(sign, R):
    assert R >= 2 and R % 2 == 0
    active = {x for x, v in sign.items() if v}
    edges = {}
    for x in active:
        neighbors = [x[:k]+(x[k]+s,)+x[k+1:] for k in range(len(x)) for s in (-1, 1)]
        edges[x] = [y for y in neighbors if sign.get(y) == sign[x]]
    full = list(components(active, edges))
    label = {x: j for j, f in enumerate(full) for x in f}
    diam = list(map(width, full))
    cap = Q(1, min(map(len, full), default=1))
    leaves = {}
    lower = upper = exact = tail = 0
    for x in active:
        j = label[x]
        # Rooted BFS independent of the full component labeling.
        seen = {x}
        todo = [x]
        escape = False
        while todo:
            for y in edges[todo.pop()]:
                if y in seen:
                    continue
                if distance(x, y) == R:
                    escape = True
                else:
                    seen.add(y)
                    todo.append(y)
        actual = Q(1, len(full[j]))
        h = min(cap, Q(1, len(seen)))
        assert seen <= full[j] and actual <= h
        assert escape or (seen == full[j] and h == actual)
        assert escape or diam[j] <= 2*R
        leaves[x] = h if escape else 0
        lower += h - leaves[x]
        upper += h
        exact += actual
        tail += actual * (diam[j] > 2*R)
    assert lower <= exact == len(full) <= upper
    assert tail == sum(d > 2*R for d in diam) <= sum(leaves.values())

    # Use the inner vertex layer for a discrete sphere. Its connected
    # patches are contained in individual components of the smaller window.
    for c in sign:
        r = R//2
        inside = {x for x in active if distance(c, x) < r}
        layer = {x for x in inside if distance(c, x) == r-1}
        touching = 0
        for piece in components(inside, edges):
            charge = sum(leaves[x] for x in piece)
            assert charge <= 1
            if charge:
                assert piece & layer
                touching += 1
        n = sum(1 for _ in components(layer, edges))
        assert sum(leaves[x] for x in inside) <= touching <= n
    return len(active), len(full), int(tail), sum(bool(x) for x in leaves.values())


def main():
    # Every signed 3 by 3 box with zero sites allowed.
    small = list(product(range(3), repeat=2))
    exhaustive = [0]*4
    for cfg in product((-1, 0, 1), repeat=len(small)):
        for i, x in enumerate(audit(dict(zip(small, cfg)), 2)):
            exhaustive[i] += x
    print("3x3 ternary patterns", 3**len(small), "totals", *exhaustive)
    rng = Random(1617)
    nodes = list(product(range(13), range(7), range(5)))
    tests = {
        "one": lambda i,j,k: 1,
        "alternating": lambda i,j,k: (-1)**(i+j+k),
        "filaments": lambda i,j,k: (-1)**(j+k),
        "bottleneck": lambda i,j,k: int(i<4 or i>8 or (j==3 and k==2)),
        "two-sign": lambda i,j,k: 1 if i<4 or i>8 or (j==3 and k==2) else -1,
        "irregular": lambda i,j,k: rng.choice((-1,0,1,1)),
    }
    print("case R sites components long_components escaping_roots")
    for name, f in tests.items():
        signs = {x:f(*x) for x in nodes}
        for R in (2,4,6):
            row = audit(signs, R)
            if name == "filaments" and R == 4:
                assert row[2] == 35
            if name == "one" and R == 4:
                assert row[-1] == len(nodes)
            print(name, R, *row)
    # Product Dirichlet modes in a unit cube, using a sup-norm window.
    # For physical radius r, integrate the nonescape indicator exactly.
    # All discontinuities are grid endpoints, or endpoints shifted by r.
    from math import lcm
    for denominator in range(2,18):
        r = Q(1,denominator)
        lengths = {}
        for n in range(1,9):
            grid = lcm(n,denominator)
            good = 0
            for j in range(grid):
                x = Q(2*j+1, 2*grid)
                a = Q(int(n*x), n)
                good += max(x-a, a+Q(1,n)-x) < r
            lengths[n] = Q(good,grid)
        for k in product(range(1,9), repeat=3):
            interior = prod(lengths[n] for n in k)
            predicted = prod(min(1,max(0,2*r*n-1)) for n in k)
            assert interior == predicted
            count = prod(k)
            long = count * (Q(1,min(k)) > 2*r)
            assert long <= count*(1-interior)
    print("cube mode and radius pairs", 16*8**3)
    print("All finite checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    main()
