"""Independent finite checks for PC-2704. Run with Python 3.9 or later."""
from fractions import Fraction as F
import json


def parameters():
    cases = 0
    for d in range(2, 17):
        for margin in (F(1, 100), F(1, 2), F(2), F(5), F(24)):
            p = 2 * d + margin
            for fraction in (F(1, 100), F(1, 2), F(99, 100)):
                eta = fraction * margin
                a = (1 + (d + eta) / (p - d)) / 2
                nu = p / 2
                q = (1 + min(nu / d, 1 / a)) / 2
                b = (1 + q * a) / 2
                u = (nu + p - d) / 2
                sigma = (1 + max(nu / u, (d + 1) / (u + 1))) / 2
                assert 0 < a < 1 and d - a * (p - d) < -eta
                assert d < nu < u < p - d and sigma * u > nu
                assert (d + 1) / (u + 1) < sigma < 1
                assert 1 < q and q * d - nu < 0 and b / q > a and b < 1
                cases += 1
    return cases


def cyclic_distance(i, j, length):
    gap = abs(i - j)
    return min(gap, length - gap)


def periodic_blocks():
    # Rectangular block products use the maximum coordinate distance. Checking
    # the one-dimensional metric inequalities checks their product implication.
    cardinality = 0
    for length in (32, 43, 64, 77, 101, 127, 151, 200):
        for side in range(2, length // 8 + 1):
            count, remainder = divmod(length, side)
            short, extra = divmod(remainder, count)
            widths = [side + short + int(k < extra) for k in range(count)]
            assert len(widths) == count and min(widths) >= side and max(widths) <= 2 * side
            blocks = [k for k, width in enumerate(widths) for _ in range(width)]
            for x, bx in enumerate(blocks):
                for y, by in enumerate(blocks):
                    dist = cyclic_distance(x, y, length)
                    groups = cyclic_distance(bx, by, count)
                    assert dist <= 2 * side * (groups + 1)
                    assert dist >= (groups - 1) * side
                    # Starting term is in the physical ball of radius side.
                    # Any extra (j-3)*side fits in the j-block ball.
                    assert groups <= 2 + (dist + side - 1) // side
                    cardinality += 1
    return cardinality


def gf2_rank(rows):
    pivots = {}
    for row in rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return len(pivots)


def code_regions():
    checked_patches = checked_loops = 0
    for length in range(4, 10):
        edges = 2 * length ** 2
        all_edges = (1 << edges) - 1

        def edge(x, y, direction):
            index = 2 * ((y % length) * length + x % length) + direction
            return 1 << index

        stars, faces = [], []
        for x in range(length):
            for y in range(length):
                stars.append(edge(x,y,0) | edge(x-1,y,0) | edge(x,y,1) | edge(x,y-1,1))
                faces.append(edge(x,y,0) | edge(x,y+1,0) | edge(x,y,1) | edge(x+1,y,1))
        stabilizers = stars + [face << edges for face in faces]
        rank = gf2_rank(stabilizers)
        assert rank == edges - 2  # four ground states

        def logical_dimension(mask):
            inside = mask | mask << edges
            outside = (all_edges ^ mask) | (all_edges ^ mask) << edges
            # Symplectic X/Z exchange permutes the two local column blocks.
            centralizer = 2 * bin(mask).count("1") - gf2_rank(s & inside for s in stabilizers)
            local_stabilizers = rank - gf2_rank(s & outside for s in stabilizers)
            return centralizer - local_stabilizers

        for x in range(length):
            for y in range(length):
                for width in range(1, length // 2 + 1):
                    mask = sum(edge(x+i,y+j,k) for i in range(width)
                               for j in range(width) for k in (0,1))
                    assert logical_dimension(mask) == 0
                    checked_patches += 1
            winding = sum(edge(x,y,1) for y in range(length))
            assert logical_dimension(winding) == 1
            checked_loops += 1
    return {"contractible_patches": checked_patches, "winding_controls": checked_loops}


def projection_and_energy():
    # Two copies of diag(0,4) shifted by +s,-s, with off-diagonal t.
    # With t=4x/(1-x²) every eigenvalue is rational. The squared sine
    # of the band rotation angle and all bounds below are also rational.
    cases = 0
    for denominator in range(7, 38):
        for numerator in range(1, denominator // 6 + 1):
            x = F(numerator, denominator)
            t = 4 * x / (1 - x*x)
            radical = 2 * (1 + x*x) / (1 - x*x)
            assert radical ** 2 == 4 + t*t
            for s in (F(0), x/3, x):
                e = t + s
                low = [2 - radical + shift for shift in (-s, s)]
                high = [2 + radical + shift for shift in (-s, s)]
                assert min(high) - max(low) >= 4 - 2*e > 0
                assert max(low) - min(low) == 2*s <= 2*e
                assert (radical-2)/(2*radical) == x*x/(1+x*x)
                assert x*x/(1+x*x) <= (2*e/(4-e)) ** 2
                cases += 1
    return cases


def perturbed_toric_code():
    # On a periodic four-edge row, Z on edges {0,2} and on edges {1,3}
    # creates the same four star defects. Their product is the winding Z loop.
    # In its sector z = +/-1 a ground vector and its four-defect partner
    # span an invariant two-dimensional subspace for the perturbed Hamiltonian.
    def star_defects(edges):
        return {j for j in range(4) if ((j in edges) + ((j-1) % 4 in edges)) % 2}

    first, second = {0, 2}, {1, 3}
    assert star_defects(first) == star_defects(second) == set(range(4))
    assert first ^ second == set(range(4)) and not star_defects(first ^ second)
    checks = 0
    for den in range(9, 41):
        for num in range(1, den // 9 + 1):
            x = F(num, den)
            t = 4*x/(1-x*x)
            rad = 4*(1+x*x)/(1-x*x)
            assert 0 < t < F(1, 2) and rad*rad == 16 + 4*t*t
            for z in (-1, 1):
                coupling = t*(1+z)
                low, high = (4-rad, 4+rad) if z == 1 else (F(0), F(8))
                assert low + high == 8 and low*high == -coupling*coupling
                # Rational ground vector (1,-x) in the coupled sector.
                amp = -x if z == 1 else F(0)
                assert coupling*amp == low and coupling + 8*amp == low*amp
                star = (1-amp*amp)/(1+amp*amp)
                assert star == (4/rad if z == 1 else 1)
            assert 0 < rad - 4 <= 4*t and 4 - 4*t > 0
            assert 0 < (1-4/rad)/2 < 1
            checks += 1
    return checks


if __name__ == '__main__':
    print(json.dumps({"rational_scale_choices": parameters(),
                      "periodic_site_pair_checks": periodic_blocks(),
                      "toric_code": code_regions(),
                      "isolated_band_examples": projection_and_energy(),
                      "perturbed_toric_torus": perturbed_toric_code()},
                     indent=2, sort_keys=True))
