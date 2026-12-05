"""Independent rational spin algebra and periodic-lattice geometry checks."""
from collections import Counter
from itertools import product
import json
import sympy as sp


def spin_algebra():
    identity = sp.eye(16)

    def swap(i, j):
        matrix = sp.zeros(16)
        for k in range(16):
            unequal = ((k >> i) ^ (k >> j)) & 1
            matrix[k ^ (unequal << i) ^ (unequal << j), k] = 1
        return matrix

    def dot(i, j):
        return (2*swap(i, j) - identity)/4

    q1, q2 = [(identity + swap(i, i+1))/2 for i in (0, 2)]
    p10, p11 = q1*(identity-q2), q1*q2
    exchange_dimers = swap(0, 2)*swap(1, 3)
    total_exchange = sum((dot(i, j) for i in (0, 1) for j in (2, 3)), sp.zeros(16))
    maps = []
    for target in (2, 3):
        triangle = dot(0, target) + dot(1, target)
        c = p11*triangle*p10
        assert c.T*c == p10/2
        assert c*c.T == p11*(identity-exchange_dimers)/4
        assert p11*triangle*p11 == p11*total_exchange/2
        assert p10*triangle*p10 == sp.zeros(16)
        assert triangle*(identity-q1) == sp.zeros(16)
        maps.append(c)
    assert maps[0] == -maps[1]


def geometry():
    side, height = 8, 4
    owners, corners = {}, {}
    for x, y, z in product(range(side), range(side), range(height)):
        if x%2 != y%2:
            continue
        square = [((x+dx)%side, (y+dy)%side, z) for dx,dy in ((0,0),(1,0),(1,1),(0,1))]
        start = (x+z)%2
        ends = {square[start], square[start+2]}
        anchor = (x,y,z)
        for spin in ends:
            assert spin not in owners
            owners[spin] = anchor
        corners[anchor] = (ends, set(square)-ends)
    assert len(owners) == side**2*height
    planar, vertical = Counter(), Counter()
    for (x,y,z),(ends,apices) in corners.items():
        expected_y_step = -1 if (x+z)%2==0 else 1
        expected = {((x+s)%side, (y+expected_y_step*s)%side, z) for s in (-1,1)}
        assert expected == {owners[site] for site in apices}
        for pair in product(ends, apices):
            planar[tuple(sorted(pair))] += 1
        upper = corners[x,y,(z+1)%height][0]
        for pair in product(ends, upper):
            vertical[tuple(sorted(pair))] += 1
    physical = {tuple(sorted(((x,y,z), ((x+dx)%side,(y+dy)%side,z))))
                for x,y,z in owners for dx,dy in ((0,1),(1,0))}
    assert set(planar) == physical and set(planar.values()) == {1}
    assert len(vertical) == 4*len(corners) and set(vertical.values()) == {1}
    return dict(dimers=len(corners), planar_bonds=len(planar), vertical_bonds=len(vertical))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    spin_algebra()
    print(json.dumps({'rational_spin_identities': 'passed', **geometry()}))
