"""Rational lower certificates for the unitary static impurity. Standard library only."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import prod
import json


SCALE = 10**23
PI_UPPER = F(355, 113)
RATIOS = [F(i, 100) for i in (85,75,65,55,45,35,30,25,20,15,10,7,5,3,2,1)]


def plus(x, y):
    return (x[0]+y[0], x[1]+y[1])


def minus(x, y):
    return (x[0]-y[1], x[1]-y[0])


def times(x, y):
    p = [a*b for a in x for b in y]
    return min(p), max(p)


def unit_log(y):
    """In units of 1/SCALE, for 1 <= y <= 2."""
    z = (y-1)/(y+1)
    term = z
    floor_sum = 0
    for k in range(28):
        floor_sum += (2*SCALE*term)//(2*k+1)
        term *= z*z
    assert 2*SCALE*F(1,3)**57/(57*(1-F(1,9))) < 1
    return floor_sum, floor_sum+29


L2 = unit_log(F(2))


@lru_cache(maxsize=None)
def log_bounds(x):
    if x == 1:
        return 0, 0
    if x < 1:
        lo, hi = log_bounds(1/x)
        return -hi, -lo
    e = x.numerator.bit_length()-x.denominator.bit_length()
    if x < 2**e:
        e -= 1
    a, b = unit_log(x/2**e)
    return F(a+e*L2[0], SCALE), F(b+e*L2[1], SCALE)


def primitive(x, y):
    # A mixed primitive of 1/(y-x) + 1/(y+x), valid for y > x >= 0.
    u, v = y+x, y-x
    return minus(times((u,u),log_bounds(u)), times((v,v),log_bounds(v)))


def rectangle(a, b, c, d):
    return minus(minus(primitive(b,d),primitive(b,c)),
                 minus(primitive(a,d),primitive(a,c)))


def determinant_interval(matrix):
    size = len(matrix)
    total = (0,0)
    for perm in permutations(range(size)):
        term = (1,1)
        for i,j in enumerate(perm):
            term = times(term, matrix[i][j])
        odd = sum(j>k for i,j in enumerate(perm) for k in perm[i+1:]) % 2
        total = minus(total,term) if odd else plus(total,term)
    return total


def grid_bound(m, u):
    # Endpoints, occupancies and all logarithm arguments are rational.
    x = [1-u**j for j in range(m+1)]
    y = [F(1)] + [1+u**j for j in range(m-1,0,-1)] + [F(6)]
    matrix = [[rectangle(a,b,c,d) for a,b in zip(x,x[1:])] for c,d in zip(y,y[1:])]
    lo, hi = determinant_interval(matrix)
    abs_low = max(lo,-hi,0)
    widths = prod(b-a for a,b in zip(x,x[1:]))*prod(d-c for c,d in zip(y,y[1:]))
    return abs_low**2/(PI_UPPER**(2*m)*widths)


def certificate(m):
    total = F(0)
    for u,v in zip(RATIOS, RATIOS[1:]+[F(0)]):
        a, b = 1-u**m, 1-v**m
        total += (b*b-a*a)*grid_bound(m,u)
    return total


def main():
    thresholds = [F(189,1000),F(1297,10**6),F(305,10**8),F(72,10**10)]
    results = []
    for n, threshold in enumerate(thresholds):
        bound = certificate(n+1)
        assert bound > threshold
        results.append({"pair_cap":n, "certified_strict_lower_bound_in_EF":str(threshold),
                        "integrated_certificate_rounded_down_to_15_places":
                            format((10**15*bound)//1, "d").zfill(16)})
    for row in results:
        value = row["integrated_certificate_rounded_down_to_15_places"]
        row["integrated_certificate_rounded_down_to_15_places"] = value[:-15]+"."+value[-15:]
    print(json.dumps(results,indent=2))


if __name__ == "__main__":
    main()
