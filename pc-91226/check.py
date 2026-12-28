"""Rational checks for the energy and geometric margins in Sections 3-5."""
from fractions import Fraction as Q
from itertools import product


def verify_algebra():
    total = 0
    for l in range(1, 65):
        for j in range(1, 257):
            r = 2*l*Q(j,256)
            got = (2*l-r)/(4*l*l) + (1-r/(2*l))**2/r
            assert got == 1/r-Q(1,2*l)
            total += 1
    print("exact rod identities", total)
    checked = 0
    for k,b in [(1,9),(3,9),(5,17),(10,31)]:
        steps = 2*b+4*k+2
        for start in range(b,steps-b-k+1):
            for l in range(k,b+1):
                val = sum(i<=start and i+l>=start+k for i in range(steps-l+1))
                assert val == l-k+1
                checked += 1
    print("interval multiplicities", checked)


def geometry():
    # Upper bound 7/h on total deficit, h >= 1000 for these numerical margins.
    h = 1000
    assert Q(12*h-7,7*h)-Q(2,100)>1
    assert Q(12,7)+Q(2,100)<2
    assert Q(30,7)+Q(1,100)+Q(1,4)+Q(1,10)<7
    assert 36 - (Q(12*h-7,2*h))**2 < Q(1,4)**2
    assert (1-Q(31,42))**2/31 > Q(1,10**5)
    assert Q(19,10)*4-Q(1,h)>Q(15,2)
    assert 3*Q(1,5)**2 < Q(96,100)**2
    assert Q(16,100)+Q(4,1000)<Q(1,5)
    assert Q(104,100)-Q(156,1000)<Q(9,10)
    # Each central forward direction has cosine >= 1-6.5/(2h)
    # to the chord. Hence the cosine between the two is >= 1-13/h.
    cos_min = 1-Q(13,h)
    # Translation along the first direction by d/h. Certify shortening
    # of the outgoing bond by at least a/h, even after ball tolerance.
    d, a = Q(16,100), Q(154,1000)
    assert 2*(2*h-Q(104,100))*(d*cos_min-a) > d*d-a*a
    assert Q(96,100)+a-Q(4,1000)>Q(11,10)
    print("insertion, distance and displacement margins verified at h >= 1000")


def pattern():
    # Verify the endpoint exception in the 1D plateau configuration.
    gap = Q(1)
    change = Q(16,100)
    values = {i:gap for i in range(-6,6)}
    values[-1] -= change
    values[0] += change
    def possible(center, coeff):
        return all(Q(9,10) <= coeff[i] <= Q(11,10)
                   for i in range(center-3,center+3))
    assert not any(possible(j,values) for j in range(-3,4))
    values[0] = gap
    assert [j for j in range(-3,4) if possible(j,values)] == [3]
    print("ignoring the shortened bond leaves exactly the center at offset +3")
    n = 0
    for gaps in product((Q(96,100),Q(104,100)),repeat=6):
        assert sum(gaps)<Q(66,10)
        assert all(Q(94,100) < v-Q(4,1000) <= v+Q(4,1000)<Q(106,100)
                   for v in gaps)
        n += 1
    print("six-step radial margin corners", n)


if __name__ == "__main__":
    assert __debug__
    verify_algebra()
    geometry()
    pattern()
