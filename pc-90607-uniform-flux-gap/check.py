"""Exact upper sums for PC-90607. Python 3, standard library, no data files."""
from collections import defaultdict
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("enable assertions")
A, B, C, D = (0, 0), (1, 0), (1, 1), (0, 1)
square = (A, B, C, D)
scale = 10**21
steps = 24


def neighbours(x):
    m, n = x
    return ((m+1, n), (m-1, n), (m, n+1), (m, n-1))


def rho(x):
    return sum(i*(i-1) + min(i, 0) for i in x)


def distance2(x):
    return sum(min(i*i, (i-1)**2) for i in x)


def w(x):
    return {1: 10, 2: 8}.get(distance2(x), 5)    # ten times the weight


def prefix(start):
    # At an exterior endpoint the denominator for that site is included.
    p = {(start, 0): scale}
    weight = defaultdict(int)
    area = defaultdict(int)
    for length in range(1, steps+1):
        q = defaultdict(int)
        for (x, sigma), v in p.items():
            for y in neighbours(x):
                t = sigma + x[1]*(y[0]-x[0])
                if y in square:
                    if length > 1:
                        tau = (y[0]-start[0])*(y[1]+start[1])
                        weight[y] += v
                        area[y] += abs(2*t-tau)*v
                        if abs(start[0]-y[0])+abs(start[1]-y[1]) == 2:
                            assert length >= 6
                else:
                    den = 10*rho(y)+6
                    q[y, t] += (5*v+den-1)//den   # round each nonnegative addend up
        p = q
    rem = F(sum(p.values()), scale)
    # At length 25+j the exit weight is at most 2 rem (3/4)^j.
    r = F(3, 4)
    s0 = 1/(1-r)
    s1 = r/(1-r)**2
    s2 = r*(1+r)/(1-r)**3
    area_factor = (27**2*s0+54*s1+s2)/4
    assert steps == 24 and area_factor == 912
    assert rem < F(24, 10**7)
    print("start", start, "prefix mass numerator at 24", sum(p.values()), "scale", scale)
    return {y: (F(weight[y], 2*scale)+8*rem,
                F(area[y], 2*scale)+area_factor*rem) for y in square}


def less(label, pair, mass, area=None):
    bound = F(mass)
    assert pair[0] < bound
    if area is not None:
        assert pair[1] < F(area)
    print(label, "mass <", mass, "area moment <", area if area else "unused")


def main():
    # Extra local check of the infinite-lattice row argument in the proof.
    for i in range(-6, 8):
        for j in range(-6, 8):
            x = i, j
            if x in square:
                continue
            assert rho(x) >= distance2(x) >= 1
            lhs = sum(w(y) for y in neighbours(x) if y not in square)
            assert lhs <= F(3, 2)*(rho(x)+F(3, 5))*w(x)
    a, b = prefix(A), prefix(B)
    less("AB", a[B], "0.080", "0.180")
    less("AD", a[D], "0.080", "0.180")
    less("BC", b[C], "0.025", "0.055")
    less("BB", b[B], "0.320")
    less("AC", a[C], "0.002", "0.010")
    less("BD", b[D], "0.003", "0.020")
    p, q = F("0.58"), F("0.525")
    j = F("0.18")*q+F("0.055")*p
    margin = F(1,4) - (p*q-F(1,4)+j) - 4*(p*q*F(".020")+j*F(".003")) - F(3,2)*F(".010")
    assert margin == F("0.0282232") > F(1,40)
    assert F(2)*F(".42")**2/F(".60") > F(1,2)
    assert F(2)*(F(".60")-F(".320")) > F(1,2)
    assert F(1,40)*F(1,2)/400/(1+F(5,2))**2 > F(1,400000)
    print("normalized minor margin >=", margin)
    # sqrt(2) > 1.414. Use conservative rational bounds throughout.
    assert F("1.414")**2 < 2
    assert F(1,4)/F("1.414") < F(".177")
    assert (F(3,2)-1/F("1.414"))*(1-F(".177"))**2-F(1,2) > F(1,32)
    print("small-h margin > 1/32")
    print("All tests passed.")


if __name__ == "__main__":
    main()
