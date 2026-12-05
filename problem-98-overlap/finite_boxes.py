"""Direct real-space cross-checks of every overlap direction on two finite tori."""
from itertools import product
from fractions import Fraction

import numpy as np


def endpoints(x, y, z):
    if (x + z) % 2 == 0:
        return ((x, y, z), (x + 1, y + 1, z))
    return ((x + 1, y, z), (x, y + 1, z))


def act(site, symmetry):
    x, y, z = site
    swap, sx, sy, sz, dx, dy, dz = symmetry
    if swap:
        x, y = y, x
    return sx*x + dx, sy*y + dy, sz*z + dz


def symmetries():
    valid = []
    for sym in product((False, True), (-1, 1), (-1, 1), (-1, 1), (0, 1), (0, 1), (0, 1)):
        for x, z in product(range(2), repeat=2):
            sites = {act(s, sym) for s in endpoints(x, x, z)}
            a, b, c = map(min, zip(*sites))
            if (a - b) % 2 or sites != set(endpoints(a, b, c)):
                break
        else:
            valid.append(sym)
    assert len(valid) == 32
    return valid


def check_box(spec, sides, seed):
    """Evaluate each orbit sum on a nonuniform product of physical spin-z eigenstates."""
    groups = spec["groups"]
    f = sum(len(g) == 2 for g in groups)
    assert all(len(g) == 2 for g in groups[:f])
    sites = [tuple(s) for g in groups for s in g]
    index = {s: i for i, s in enumerate(sites)}
    left, right = [], []
    for a, b in spec["bonds"]:
        left.append([index[tuple(p)] for p in a])
        right.append([index[tuple(p)] for p in b])
    directions = np.asarray(spec["terms"], dtype=np.int64)
    e1, m1, e2, m2 = directions[:, 1:].T
    marks = spec["square_masks"]
    difference = np.zeros(len(directions), dtype=np.int64)
    spins = np.random.default_rng(seed).choice((-1, 1), size=sides)
    denominator = 1 << f
    patterns = np.arange(denominator)
    counts = np.asarray([mask.bit_count() for mask in range(denominator)])
    local_d = local_p = 0

    def spin(site):
        return int(spins[tuple(x % period for x, period in zip(site, sides))])

    def occupied_weight(x, y, z):
        a, b = endpoints(x, y, z)
        return denominator if spin(a) == spin(b) else denominator // 2

    physical_d = physical_p = 0
    for x, y, z in product(*(range(n) for n in sides)):
        if (x - y) % 2 == 0:
            physical_d += occupied_weight(x, y, z)
        else:
            # Four occupied dimer anchors surround this empty physical plaquette.
            neighbors = ((x-1, y), (x+1, y), (x, y-1), (x, y+1))
            down = sum(occupied_weight(a, b, z) != denominator for a, b in neighbors)
            physical_p += denominator >> down

    actions = symmetries()
    for sym in actions:
        image = np.asarray([act(s, sym) for s in sites])
        for shift in product(*(range(0, n, 2) for n in sides)):
            wrapped = (image + shift) % sides
            signs = spins[tuple(wrapped.T)]
            mismatch = sum((int(signs[2*i] != signs[2*i+1]) << i) for i in range(f))
            occupations = denominator >> counts[patterns & mismatch]
            # Four times a physical dot product on this product state. Channel zero is I.
            edges = np.asarray([4, *(int(signs[a].sum()) * int(signs[b].sum())
                                      for a, b in zip(left, right))])
            difference += edges[e1]*occupations[m1] - edges[e2]*occupations[m2]
            local_d += sum(int(occupations[1 << i]) for i in range(f))
            local_p += sum(int(occupations[m]) for m in marks)
    assert not np.any(difference)
    assert 4 * local_d == len(actions) * f * physical_d
    if marks:
        assert 4 * local_p == len(actions) * len(marks) * physical_p
    return len(directions)


def check_simple_energy(record, coupling, interlayer, sides, seed):
    """Sum weighted physical exchanges directly on a nonuniform rectangular torus."""
    coefficients = record["rational_certificate"]
    assert Fraction(coefficients["g"]) == coupling
    assert all(op[0] in ("q", "p", "v") for op in record["operators"])
    pairs = [endpoints(u+v, v-u, z) for u,v,z in record["points"]]
    pairs += [(tuple(p),) for p in record["extra"]]
    spins = np.random.default_rng(seed).choice((-1,1), size=sides)

    def spin(site):
        return int(spins[tuple(x % period for x,period in zip(site, sides))])

    intra = planar = vertical = 0
    for x,y,z in product(*(range(n) for n in sides)):
        s = spin((x,y,z))
        planar += s*(spin((x+1,y,z)) + spin((x,y+1,z)))
        if (x-y) % 2 == 0:
            a,b = map(spin, endpoints(x,y,z))
            c,e = map(spin, endpoints(x,y,z+1))
            intra += 3+a*b
            vertical += (a+b)*(c+e)

    local = 0
    actions = symmetries()
    for sym in actions:
        image = [tuple(act(p, sym) for p in group) for group in pairs]
        for shift in product(*(range(0,n,2) for n in sides)):
            values = [tuple(spin(tuple(x+y for x,y in zip(p,shift))) for p in group) for group in image]
            for weight,op in zip(coefficients['numerators'],record['operators'],strict=True):
                if op[0] == 'q':
                    a,b = values[op[1]]
                    local += weight*(3+a*b)
                else:
                    kind,i,j,k = op
                    assert (kind == 'v' and k == 2) or (kind == 'p' and k in (0,1))
                    right = sum(values[j]) if kind == 'v' else values[j][k]
                    local += weight*sum(values[i])*right
    assert Fraction(4*local, len(actions)*coefficients['denominator']) == intra+coupling*planar+interlayer*vertical
