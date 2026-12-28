"""Exact checks of two estimates in Sections 3 and 4, on finite models only."""
from fractions import Fraction as Q
from itertools import product


def layers(count=48):
    missing = Q()
    full = Q()
    mass = Q()
    for n in range(1, count + 1):
        d = Q(1, 2**n)
        # Plateau one on [-d/2,d/2], zero outside [-d,d], linear ramps.
        half_area = d/2 + d/4
        half_variation = (2/d)*(d/2)
        assert half_variation == 1
        missing += half_area
        full += half_area + half_variation
        # The finite model uses small supporting label area, not the Gaussian schedule.
        mass += 2*(half_area + half_variation)*Q(1, 2**(n*n))
        assert missing < Q(3, 4)
        assert full - missing == n and mass < 3
    return count, missing, full, mass


def cyclic_tests():
    # Each unit of the underlying clock is divided into w discrete ticks.
    # The first k sites form the open-region analogue, one site is outside.
    # Count all initial ticks, including those not initially in a thin layer.
    checked = active = late = 0
    witness = None
    for k in (1, 2, 3):
        for early in product((1, 2), repeat=k):
            for added in product((0, 1, 3, 7), repeat=k):
                g = []
                for e, a in zip(early, added):
                    g.extend([Q(a, e+a)]*(e+a))
                inside = len(g)
                g.extend([Q(0)]*2)
                assert sum(g) == sum(added)
                for T in range(2*sum(early), len(g)+1):
                    checked += 1
                    occupied = [i for i in range(len(g))
                                if all((i+j) % len(g) < inside for j in range(T))]
                    assert len(occupied) == max(0, inside-T+1)
                    if occupied:
                        active += 1
                    for i in occupied:
                        assert 2*sum(g[i:i+T]) >= T
                        if g[i] == 0:
                            late += 1
                            if witness is None:
                                witness = (early, added, T, i)
                    # Sum over all starts = T times the invariant mass of g.
                    assert 2*sum(added) >= len(occupied)
                    assert sum(sum((g+g)[i:i+T]) for i in range(len(g))) == T*sum(added)
    assert checked and active and late and witness
    return checked, active, late, witness


if __name__ == "__main__":
    n, short, long, mass = layers()
    print("Nested layers:", n, "time without variation < 3/4:", short < Q(3, 4),
          "variation contribution:", long-short, "total added mass < 3:", mass < 3)
    m, a, b, witness = cyclic_tests()
    print("Finite clock tests:", m, "nonempty confinement:", a,
          "confined starts outside the late layers:", b)
    print("First such example (early, added, time, start):", witness)

