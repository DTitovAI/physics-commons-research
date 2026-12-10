"""Exact local models for weakly entangled pairs and their erased Bell tables."""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
import json


ETA, LOSS = F(2, 3), F(1, 3)
PLUS, MINUS, MISS = range(3)
BASIS = tuple(tuple(F(i == j) for j in range(3)) for i in range(3))


def norm(z):
    return z[0] ** 2 + z[1] ** 2


def scaled(t, z):
    return t * z[0], t * z[1]


def from_one(z):
    h = 1 / (1 + norm(z))
    return ETA * h, ETA * (1 - h), LOSS


def from_zero(z):
    p, m, loss = from_one(z)
    return m, p, loss


def quantum(q, z, w, eta):
    """Use all four Born amplitudes before computing either single."""
    x, y = z
    u, v = w
    re, im = x*u - y*v, x*v + y*u
    den = (1 + q*q) * (1 + norm(z)) * (1 + norm(w))
    p = [[norm((re+q, im))/den, norm((x-q*u, y+q*v))/den],
         [norm((u-q*x, v+q*y))/den, norm((1+q*re, q*im))/den]]
    assert sum(map(sum, p)) == 1
    return [[eta*eta*p[a][b] if a < 2 and b < 2 else
             eta*(1-eta)*sum(p[a]) if a < 2 else
             eta*(1-eta)*(p[0][b]+p[1][b]) if b < 2 else (1-eta)**2
             for b in range(3)] for a in range(3)]


@dataclass
class Block:
    weight: F
    alice: list
    bob: list


def projection(blocks, x, y, a, b):
    return sum((h.weight*h.alice[x][a]*h.bob[y][b] for h in blocks), F(0))


def build_rare(q, az, bz, sa, sb, target):
    # Singular settings occupy the first sa/sb entries, beginning with the axis.
    assert norm(az[0]) == norm(bz[0]) == 0
    p = q*q/(1+q*q)
    c, d = ETA**2 * p, ETA*LOSS*p
    blocks = []

    def arm(zs, count, axis_output, tilt_clicks):
        result = [BASIS[axis_output]]
        for z in zs[1:count]:
            h = 1 / (1 + norm(z))
            result.append((h, 1-h, F(0)) if tilt_clicks else BASIS[MISS])
        return result + [from_one(z) for z in zs[count:]]

    for weight, a0, b0, active in [(c/2, PLUS, PLUS, 0), (c/2, PLUS, PLUS, 1),
                                   (d, PLUS, MISS, 1), (d, MISS, PLUS, 0)]:
        blocks.append(Block(weight, arm(az, sa, a0, active == 0),
                            arm(bz, sb, b0, active == 1)))
    for i, j in product(range(1, sa), range(1, sb)):
        a, b = [BASIS[MINUS]]*len(az), [BASIS[MINUS]]*len(bz)
        a[i] = b[j] = BASIS[PLUS]
        blocks.append(Block(target[i][j][PLUS][PLUS], a, b))

    # Complete each single, conditional on every opposite setting.
    for side, own_count, opposite_count in [(0, sa, len(bz)), (1, sb, len(az))]:
        for i in range(1, own_count):
            answers = []
            total = None
            for j in range(opposite_count):
                if side == 0:
                    remainder = [target[i][j][PLUS][b] - projection(blocks, i, j, PLUS, b)
                                 for b in range(3)]
                else:
                    remainder = [target[j][i][a][PLUS] - projection(blocks, j, i, a, PLUS)
                                 for a in range(3)]
                if total is None:
                    total = sum(remainder)
                assert total == sum(remainder) and total > 0 and min(remainder) >= 0
                if j < (sb if side == 0 else sa):
                    assert remainder[PLUS] == 0
                answers.append(tuple(v/total for v in remainder))
            own = [BASIS[MINUS]]*(len(az) if side == 0 else len(bz))
            own[i] = BASIS[PLUS]
            blocks.append(Block(total, own if side == 0 else answers,
                                answers if side == 0 else own))
    assert all(h.weight >= 0 and all(min(row) >= 0 and sum(row) == 1
                                     for row in h.alice+h.bob) for h in blocks)
    return blocks


def flag_completion(blocks, x, y, a, b):
    """Integrate over the independent flags, including the unallocated mass."""
    ordinary = (F(0), ETA, LOSS)
    total = sum(h.weight for h in blocks)
    assert total <= LOSS**2
    value = (1-total/LOSS**2)*ordinary[a]*ordinary[b]
    for h in blocks:
        alpha, beta = h.alice[x], h.bob[y]
        # When both flags occur, replace a minus/miss projection by the originals.
        am = (F(0), 1-alpha[MISS], alpha[MISS])
        bm = (F(0), 1-beta[MISS], beta[MISS])
        value += h.weight*(ordinary[a]*ordinary[b]/LOSS**2
                           + alpha[a]*beta[b] - am[a]*bm[b])
    return value


def reference(zs, singular):
    return [({MINUS: ETA, MISS: LOSS} if i < singular else dict(enumerate(from_zero(z))))
            for i, z in enumerate(zs)]


def verify(q, az, bz, sa, sb, enumerate_strings=False):
    m, n = len(az), len(bz)
    target = [[quantum(q, z, w, ETA) for w in bz] for z in az]
    blocks = build_rare(q, az, bz, sa, sb, target)
    weight = sum(h.weight for h in blocks)
    r = 1 - weight
    pi, sigma = reference(az, sa), reference(bz, sb)
    residual = [[[[target[x][y][a][b] - projection(blocks, x, y, a, b)
                   for b in range(3)] for a in range(3)] for y in range(n)] for x in range(m)]
    for x, y, a, b in product(range(m), range(n), range(3), range(3)):
        if a not in pi[x] or b not in sigma[y]:
            assert residual[x][y][a][b] == 0
    u = [{a: sum(residual[x][0][a])/p-r for a, p in ref.items()}
         for x, ref in enumerate(pi)]
    v = [{b: sum(row[b] for row in residual[0][y])/p-r for b, p in ref.items()}
         for y, ref in enumerate(sigma)]
    hxy = [[{(a, b): residual[x][y][a][b]/(pa*pb)-r-u[x][a]-v[y][b]
             for a, pa in pi[x].items() for b, pb in sigma[y].items()}
            for y in range(n)] for x in range(m)]
    for x in range(m):
        assert sum(pi[x][a]*u[x][a] for a in pi[x]) == 0
    for y in range(n):
        assert sum(sigma[y][b]*v[y][b] for b in sigma[y]) == 0
    for x, y in product(range(m), range(n)):
        for a in pi[x]:
            assert sum(sigma[y][b]*hxy[x][y][a, b] for b in sigma[y]) == 0
        for b in sigma[y]:
            assert sum(pi[x][a]*hxy[x][y][a, b] for a in pi[x]) == 0
    lower = (r + sum(min(row.values()) for row in u+v)
             + sum(min(values.values()) for row in hxy for values in row))
    flags = sa == m and sb == n
    if not flags:
        assert lower > 0
    strings_checked = 0
    if enumerate_strings:
        # Accumulate the background from complete hidden assignments independently.
        table = [[[[F(0) for b in range(3)] for a in range(3)] for y in range(n)]
                 for x in range(m)]
        for es in product(*pi):
            for fs in product(*sigma):
                p = F(1)
                density = r + sum(u[x][e] for x, e in enumerate(es))
                density += sum(v[y][f] for y, f in enumerate(fs))
                for x, e in enumerate(es):
                    p *= pi[x][e]
                    for y, f in enumerate(fs):
                        density += hxy[x][y][e, f]
                for y, f in enumerate(fs):
                    p *= sigma[y][f]
                assert density >= 0
                for x, e in enumerate(es):
                    for y, f in enumerate(fs):
                        table[x][y][e][f] += p*density
                strings_checked += 1
        assert table == residual

    thinning = F(33, 50)/ETA
    discard = ((thinning, 0, 1-thinning), (0, thinning, 1-thinning), (0, 0, 1))
    for x, y in product(range(m), range(n)):
        model = []
        for a in range(3):
            outcomes = []
            for b in range(3):
                if flags:
                    value = flag_completion(blocks, x, y, a, b)
                else:
                    value = projection(blocks, x, y, a, b)
                    if a in pi[x] and b in sigma[y]:
                        value += pi[x][a]*sigma[y][b]*(r+u[x][a]+v[y][b]+hxy[x][y][a, b])
                outcomes.append(value)
            model.append(outcomes)
        assert model == target[x][y]
        thinned = [[sum(model[u0][v0]*discard[u0][a]*discard[v0][b]
                        for u0, v0 in product(range(3), repeat=2)) for b in range(3)]
                   for a in range(3)]
        assert thinned == quantum(q, az[x], bz[y], F(33, 50))
    return dict(settings=[m, n], singular=[sa, sb], q=str(q), rare_weight=float(weight),
                completion="two independent flags" if flags else "product-density correction",
                density_lower_bound=float(lower) if not flags else None,
                background_strings_enumerated=strings_checked, exact_cells=m*n*9*2)


if __name__ == "__main__":
    axis = (F(0), F(0))
    ring = [(F(1), F(0)), (F(-1), F(0)), (F(0), F(2)), (F(0), F(-1, 2)),
            (F(3, 5), F(4, 5)), (F(4, 5), F(-3, 5)), (F(1), F(1))]
    s = F(1, 19)
    aa = [axis]+[scaled(s, z) for z in ring]
    bb = [axis]+[scaled(-s, z) for z in ring[::-1]]
    results = [verify(s*s, aa, bb, 8, 8)]
    # Distinct non-coplanar regular directions mixed with two singular scales.
    s = F(1, 96)
    aa = [axis, scaled(s, ring[0]), scaled(3*s, ring[4]), scaled(s*s*8, ring[6]),
          *ring[2:6]]
    bb = [axis, scaled(-s, ring[0]), scaled(s/2, ring[5]), *ring[:5]]
    results.append(verify(s*s, aa, bb, 4, 3))
    results.append(verify(s*s, [axis, aa[1], ring[5]], [axis, bb[1], ring[4]], 2, 2,
                          enumerate_strings=True))
    endpoint = F(1, 350)
    assert F(256, 3)*endpoint < LOSS and ETA*(56*endpoint+16*endpoint**2) < LOSS**2
    print(json.dumps({"uniform_interval":str(endpoint),"cases":results}, indent=2))
