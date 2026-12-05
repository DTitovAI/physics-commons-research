"""Exact checks with rational Bloch vectors and rational cos(2 theta), sin(2 theta)."""
from itertools import product
from math import prod
import json


def all_nonzero(bloch, axes, cosine, sine):
    for chosen in product((0, 1), repeat=len(axes)):
        q = [axis if use else 0 for use, axis in zip(chosen, axes)]
        odd = sum(axis in (1, 3) for axis in q) % 2
        if not cosine and odd:
            # Work with the Clifford image of the input group, ignoring its signs.
            q = [axis ^ 2 for axis in q]
        first = prod(v[a] for v, a in zip(bloch, q))
        if odd:
            # I Z=Z, X Z=-iY, Z Z=I, Y Z=iX.
            exponent = (1 + sum((0, 3, 0, 1)[a] for a in q)) % 4
            assert exponent in (0, 2)
            second = (-1 if exponent == 2 else 1)*prod(v[a^2] for v,a in zip(bloch,q))
            result = cosine*first + sine*second
        else:
            result = first
        if not result:
            return False
    return True


def verify():
    # Tuple order is identity, X, Z, Y. Each coordinate shares the identity denominator.
    points = [(5,5,0,0),(5,0,0,-5),(5,3,0,4),(5,-4,0,3),
              (5,0,5,0),(5,0,-5,0),(5,3,4,0),(3,-2,1,2)]
    assert all(v[0]**2==sum(x*x for x in v[1:]) for v in points)
    angles = [(1,0),(-1,0),(0,1),(0,-1)] + list(product((3,-3),(4,-4)))
    angles += list(product((4,-4),(3,-3)))
    tests = 0
    for n in range(1,5):
        for b in product(points,repeat=n):
            for c,s in angles:
                axes = [2 if v[2] else (1 if v[1] else 3) for v in b]
                if not all_nonzero(b,axes,c,s):
                    F = [j for j,v in enumerate(b) if not v[2]]
                    assert c and len(F)%2 and all(b[j][1] and b[j][3] for j in F)
                    j=F[0]
                    axes[j] ^= 2
                    assert all_nonzero(b,axes,c,s)
                tests += 1
    return {'maximum_active_qubits':4,'single_qubit_grid_size':len(points),
            'rotation_angles':len(angles),'verified_cases':tests}


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
