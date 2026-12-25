"""Exact finite-stage geometry and preservation of selected grids. Python 3.9+."""
from fractions import Fraction as Q
from itertools import product

rho = Q(1, 2)
tau = Q(1, 2**22)
band = (Q(1, 8), Q(15, 8))
source = [(Q(1, 2), Q(3, 2))]


def moments():
    m = sum(y - x for x, y in source)
    J = sum((y*y - x*x)/2 for x, y in source)
    return m, J, m*m/rho - 2*J


def present(x):
    return any(a < x < b for a, b in source)


def clear(a, b, n):
    # No point of the closed interval lies on this grid.
    return (a*n).__ceil__() > (b*n).__floor__()


def grid(n):
    # Index intervals of all positive occupied mesh sites.
    out = []
    for a, b in source:
        lo, hi = (a*n).__floor__()+1, (b*n).__ceil__()-1
        if lo <= hi:
            if out and out[-1][1]+1 == lo:
                lo, _ = out.pop()
            out.append((lo, hi))
    return out


def move(center, length, displacement, grids, n):
    m, J, D = moments()
    a, b = center-length/2, center+length/2
    c, d = a+displacement, b+displacement
    assert band[0] < c < d < band[1]
    assert all(clear(a, b, h) and clear(c, d, h) for h in grids)
    assert all(d < x or y < c for x, y in source)
    old, = [(x, y) for x, y in source if x < a < b < y]
    before = grid(n)
    assert present(center) and not present(center+displacement)
    source.remove(old)
    source.extend([(old[0], a), (b, old[1]), (c, d)])
    source.sort()
    assert moments() == (m, J+length*displacement, D-2*length*displacement)
    assert m == 2*rho
    for h, oldgrid in grids.items():
        assert grid(h) == oldgrid
    assert not present(center) and present(center+displacement)
    assert (center*n).denominator == ((center+displacement)*n).denominator == 1
    assert grid(n) != before
    assert sum(y-x+1 for x,y in grid(n)) == sum(y-x+1 for x,y in before)


def geometry():
    m, J, D = moments()
    a = max(Q(0), -D/(2*m))
    b = a+m/rho
    assert a < band[0] and b > band[1]
    assert not D or (D < 0) == (a > 0)
    def v(x):
        return rho*(b-x)**2-sum(max(Q(0), t-x)**2-max(Q(0), s-x)**2
                                for s, t in source)
    assert v(a) == max(D, Q(0)) and v(b) == 0
    assert rho*(b-a) == m
    if D <= 0:
        assert rho*(b*b-a*a)/2 == J
    points = [a]+[x for ab in source for x in ab]+[b]
    for x, y in zip(points, points[1:]):
        z = (x+y)/2
        k = rho-int(present(z))
        assert v(x)+v(y)-2*v(z) == k*(y-x)**2/2
        assert v(z) > 0
        if x > a:
            assert v(x) > 0
        if k > 0:
            vertex = z-(v(y)-v(x))/(2*k*(y-x))
            if x < vertex < y:
                assert v(vertex) > 0


def test_suppression():
    # Three sites, two active boundary sources. First arrow at each boundary
    # can point inward. All later boundary arrows exit. At most two deliveries
    # to the center and hence at most three inputs at either boundary.
    cases = 0
    for left, right, c1, c2 in product((0, 1), repeat=4):
        visits = occupied = 0
        for bits in product((0, 1), repeat=8):
            def least(suppress):
                jumps = (0, 0, 0)
                for _ in range(12):
                    a, b, c = jumps
                    inbound = left*int(a > 0)+right*int(c > 0)
                    west = sum((c1, c2)[:b])
                    i, j, k = 1+west, inbound, 1+b-west
                    change = (i-bits[i-1], j-(bits[2+j] if j and not suppress else 0),
                              k-bits[4+k])
                    assert all(x <= y for x,y in zip(jumps, change))
                    if change == jumps:
                        return change, j
                    jumps = change
                raise AssertionError('first fixed point not reached')
            original, inputs = least(False)
            forced, count = least(True)
            assert (inputs > 0) == (count > 0)
            visits += int(inputs > 0)
            occupied += inputs-original[1]
            if inputs and original[1] == inputs:
                assert original == forced and bits[2+count] == 0
            cases += 1
        assert visits <= 2*occupied <= 2*visits
    print('Three-site suppression cases with fair sleep bits:', cases)


if __name__ == '__main__':
    assert __debug__
    assert moments() == (1, 1, 0)
    m, J, _ = moments()
    assert m*m/rho - J != 0  # omitting the factor two breaks contact
    test_suppression()
    geometry()
    fixed = {}
    checks = 0
    for j in range(1, 13):
        s = (1+rho)/2
        n = 16*2**j
        length = tau/(4*s) if j == 1 else 3*tau/(4*s*2**(j-1))
        move(1+Q(1, n), length, (-1)**(j-1)*s, fixed, n)
        assert moments()[2] == (-1)**j*tau/2**j
        geometry()
        checks += len(fixed)
        fixed[n] = grid(n)
    assert checks == 66
    print('Reference contact and 12 mass-preserving alternating stages passed exactly.')
    print('All 12 new grids changed at fixed count. All 66 earlier-grid comparisons passed.')
    print('Illustrative rho=1/2. Test grids are not chosen by the visit probabilities.')
