"""Exact inertia diagnostics on a finite graph analogue, not a PDE solver."""
from fractions import Fraction as Q

POLES = tuple(map(Q, ('4/5', '1', '59/50', '11/5', '12/5', '53/20')))
TARGETS = (POLES[1], POLES[4])
MARKERS = (POLES[0], POLES[2], POLES[3], POLES[5])


def negative_count(t, pol, fixed, M=10**7, hub_mass=Q(1, 10),
                   leaf_mass=Q(1, 100), satellite=Q(1, 4), bridge=Q(0)):
    # Boundary node 0. Per assembly, hub i, dominant leaf a, satellite b.
    # A small new conductor can replace a little of a host edge.
    size = 1 + 3*len(POLES)
    mat = [[Q(0)] * size for _ in range(size)]
    def edge(x, y, k):
        mat[x][x] += k
        mat[y][y] += k
        mat[x][y] -= k
        mat[y][x] -= k
    host = Q(1) if pol == 'TE' else Q(1, M)
    mat[0][0] -= t*host/2
    for j, p in enumerate(POLES):
        i = 1 + 3*j
        mat[i][i] -= t*host*hub_mass
        mat[i+1][i+1] -= t*leaf_mass
        mat[i+2][i+2] -= t*leaf_mass*satellite
        stiff = (M*(1-bridge)+bridge if pol == 'TE' else Q(1))
        edge(0, i, leaf_mass*stiff/100)
        edge(i, i+1, leaf_mass*p)
        edge(i, i+2, leaf_mass*4)
    # Exact congruence. Reverse order eliminates both leaves before each hub.
    count = 0
    for j in range(size-1, int(fixed)-1, -1):
        a = mat[j][j]
        assert a
        count += int(a < 0)
        neighbors = [v for v in range(int(fixed), j) if mat[v][j]]
        for v in neighbors:
            for w in neighbors:
                mat[v][w] -= mat[v][j]*mat[j][w]/a
    return count


def bracket(**params):
    results = []
    for s in TARGETS:
        for pol in ('TE', 'TM'):
            lo = negative_count(s*Q(10009, 10000), pol, True, **params)
            hi = negative_count(s*Q(10011, 10000), pol, False, **params)
            assert lo == hi
            results.append((str(s), pol, lo))
    for p in MARKERS:
        n = [negative_count(p+h, 'TE', False, **params)
             for h in (-Q(1, 12), Q(1, 12))]
        assert n[1] > n[0]
    return results


if __name__ == '__main__':
    print('Finite graph diagnostic only, exact rational congruences.')
    print('target, polarization, D lower = N upper negative count')
    for item in bracket():
        print(*item)
    print('All four marker intervals contain graph TE spectrum.')
    # Free star with massless hub, satellite mass fraction b of the main.
    for p in POLES:
        eig = lambda b: 4*p*(1+1/b)/(4+p)
        assert eig(Q(1, 5)) > eig(Q(1, 4)) > max(TARGETS)
    print('Free star satellite monotonicity on six templates passed.')
