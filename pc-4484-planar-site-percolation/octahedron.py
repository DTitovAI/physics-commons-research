"""Independently enumerate the open vertices of every possible octahedral block."""
from fractions import Fraction as Q
from itertools import combinations


def adjacent(i,j):
    return i//2 != j//2


def matchings(vertices):
    if not vertices:
        yield []
        return
    a, *rest = vertices
    for b in rest:
        if adjacent(a,b):
            for tail in matchings([v for v in rest if v != b]):
                yield [(a,b)]+tail


def offspring_coefficients(entry, seed, exits):
    others = sorted(set(range(6))-set(entry))
    counts = [[0]*5 for _ in range(2)]
    for k in range(5):
        for extra in combinations(others,k):
            occupied = set(seed) | set(extra)
            reached = set(seed)
            frontier = list(seed)
            while frontier:
                current = frontier.pop()
                for v in occupied-reached:
                    if adjacent(current,v):
                        reached.add(v)
                        frontier.append(v)
            for port in exits:
                size = len(reached.intersection(port))
                if size:
                    counts[size-1][k] += 1
    return counts


def determinant(p):
    return 1-4*p+2*p*p+p*(1-p)**3*(1-2*p*p)


def verify():
    layouts = list(matchings(list(range(6))))
    assert len(layouts)==8
    configurations = 0
    for ports in layouts:
        for entrance in ports:
            exits = [port for port in ports if port != entrance]
            for seed in [(entrance[0],),(entrance[1],),entrance]:
                table = offspring_coefficients(entrance,seed,exits)
                configurations += 16
                # Five exact values determine each polynomial of degree at most four.
                for j in range(5):
                    p = Q(j,4)
                    w = [p**k*(1-p)**(4-k) for k in range(5)]
                    observed = [sum(a*b for a,b in zip(row,w)) for row in table]
                    expected = [4*p*(1-p),2*p*p]
                    if len(seed)==1:
                        expected[0] -= p*(1-p)**3
                    assert observed == expected
    lo,hi = Q(0),Q(1,2)
    for _ in range(65):
        m = (lo+hi)/2
        if determinant(m)>0:
            lo = m
        else:
            hi = m
    scale = 10**14
    low,high = lo*scale//1,-(-hi*scale//1)
    assert determinant(Q(low,scale)) > 0 > determinant(Q(high,scale))
    print(f'{len(layouts)} port matchings, {configurations} labelled local configurations.')
    print('Each entry of both mean offspring rows agrees as a polynomial.')
    print(f'Critical probability in [0.{low:014d}, 0.{high:014d}].')


if __name__ == '__main__':
    verify()
