"""Rebuild the plaquette certificate and independently audit the sharp fugacity ceiling.

Only the Python standard library is used. Run: python3 regroup.py OUTPUT_DIR
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
import json
from math import prod
from pathlib import Path

NT = 8
ALL = (1 << 16) - 1
RUNG = [(2*t, 2*t+1) for t in range(NT)]
TIME = [(2*t+x, 2*((t+1) % NT)+x) for t in range(NT) for x in range(2)]
EDGES = RUNG + TIME
LINK_DEN = (1, 3, 12)
SITE = (6, 6, 3)
SCALE = 12**4
REP = sum(row << (2*t) for t, row in enumerate((3, 2, 2, 2, 3, 1, 1, 1)))
NEIGHBORS = [sum(1 << (i ^ a ^ b) for a, b in EDGES if i in (a,b)) for i in range(16)]


def bareiss(rows):
    n = len(rows)
    if n == 0:
        return 1
    sign, previous = 1, 1
    for col in range(n-1):
        if rows[col][col] == 0:
            other = next((i for i in range(col+1,n) if rows[i][col]), None)
            if other is None:
                return 0
            rows[col], rows[other] = rows[other], rows[col]
            sign = -sign
        pivot = rows[col][col]
        for row in rows[col+1:]:
            off = row[col]
            for j in range(col+1,n):
                row[j] = (row[j]*pivot - off*rows[col][j]) // previous
            row[col] = 0
        previous = pivot
    return sign*rows[-1][-1]


def hopping(z):
    """Integer-scaled staggered matrix, with temporal antiperiodicity."""
    z = Fraction(z)
    matrix = [[Fraction(i == j) for j in range(16)] for i in range(16)]
    for e, (i,j) in enumerate(EDGES):
        eta = (-1)**(i//2) if e < NT else 1
        multiplier = -z if e >= NT and i//2 == NT-1 else Fraction(1)
        matrix[i][j] = eta*multiplier
        matrix[j][i] = -eta/multiplier
    scale = abs(z.numerator*z.denominator)
    return [[int(v*scale) for v in row] for row in matrix], scale


MATRICES = {z: hopping(z) for z in (1,-1,2)}


def determinant(mask, z):
    sites = [i for i in range(16) if mask >> i & 1]
    matrix, scale = MATRICES[z]
    value = bareiss([[matrix[i][j] for j in sites] for i in sites])
    return Fraction(value, scale**len(sites))


@lru_cache(maxsize=None)
def polynomial(mask):
    plus, minus = determinant(mask,1), determinant(mask,-1)
    center, slope = (plus+minus)/2, (plus-minus)/4
    quadratic = Fraction()
    if mask == ALL:
        x = Fraction(5,2)
        quadratic = (determinant(mask,2) - center - x*slope)/(x*x-4)
    result = center - 4*quadratic, slope, quadratic
    assert all(c.denominator == 1 for c in result)
    return tuple(map(int,result))


def rotation(bag, steps):
    shift = 2*steps
    return ((bag << shift) | (bag >> (16-shift))) & ALL


def patch(t):
    later, before = (t+1) % NT, (t-1) % NT
    corners = (*RUNG[t], *RUNG[later])
    internal = (t, later, NT+2*t, NT+2*t+1)
    crossing = (NT+2*before, NT+2*before+1, NT+2*later, NT+2*later+1)
    return corners, internal, crossing


def available(bag, t, boundary):
    corners, internal, crossing = patch(t)
    outside = bag & ~sum(1 << i for i in corners)
    edges = internal + crossing
    fixed = sum(3 << (2*i) for i in edges)
    result = []
    for local in range(16):
        full = outside | sum(1 << p for i,p in enumerate(corners) if local >> i & 1)
        for dimers in product(range(3),repeat=4):
            occupations = dimers + boundary
            if any(k and any(full >> j & 1 for j in EDGES[e])
                   for e,k in zip(edges,occupations)):
                continue
            monomers = [3-sum(k for e,k in zip(edges,occupations) if p in EDGES[e])
                        for p in corners if not (full >> p & 1)]
            if any(n < 0 or n > 2 for n in monomers):
                continue
            weight, rem = divmod(SCALE*prod(SITE[n] for n in monomers),
                                 prod(LINK_DEN[k] for k in dimers))
            assert rem == 0
            coefficients = tuple(weight*c for c in polynomial(full))
            encoding = sum(k << (2*i) for k,i in zip(occupations,edges))
            result.append((full, local, dimers, coefficients, fixed, encoding))
    return result


def audit_masks():
    survivors, bad = 0, []
    for mask in range(ALL+1):
        outside = ALL ^ mask
        if any((outside >> i & 1) and not (outside & n) for i,n in enumerate(NEIGHBORS)):
            continue
        survivors += 1
        a,b,c = polynomial(mask)
        assert a + 2*b + 4*c > 0 and c >= 0
        if b < 0:
            assert (a,b,c) == (123,-1,0)
            bad.append(mask)
    assert sorted(bad) == sorted(rotation(REP,k) for k in range(NT))
    return survivors, len(bad)


def build():
    groups, thresholds = [], []
    used = defaultdict(list)
    def conflicts(member):
        mask, _, _, _, bits, code = member
        return any((code ^ oldcode) & bits & oldbits == 0 for oldbits,oldcode in used[mask])
    for case in (1,2):
        for shift in range(NT):
            bag = rotation(REP,shift)
            t = (shift + (case == 2)) % NT
            boundary = (0,0,1,0)
            negative_dimers = (0,0,0 if case == 1 else 2,0)
            entries = available(bag,t,boundary)
            negative = next(m for m in entries if m[0]==bag and m[2]==negative_dimers)
            assert not conflicts(negative)
            partners = [m for m in entries if m[0]!=bag and not conflicts(m)]
            assert all(m[3][1:] == (0,0) for m in partners)
            partners.sort(key=lambda m:(-m[3][0],m[1],m[2]))
            chosen = [negative] + partners[:31]
            for member in chosen:
                assert not conflicts(member)
                used[member[0]].append(member[-2:])
            coefficients = list(map(sum, zip(*(m[3] for m in chosen))))
            thresholds.append(str(Fraction(coefficients[0], -coefficients[1])))
            corners = patch(t)[0]
            groups.append(dict(time=t, outside_bag=bag & ~sum(1<<p for p in corners),
                               crossing=boundary, coefficients=coefficients,
                               members=[dict(bag=m[1],dimers=m[2]) for m in chosen]))
    return groups, dict(Counter(thresholds))


def obstruction():
    """Eight possibilities for the plaquette containing the fixed all-single-dimer atom."""
    occupied = {i for i,(a,b) in enumerate(EDGES) if not REP & ((1<<a)|(1<<b))}
    assert occupied == {10,12,19,21}
    ceilings = []
    for t in range(8):
        _, inside, crossing = patch(t)
        boundary = tuple(int(i in occupied) for i in crossing)
        dimers = tuple(int(i in occupied) for i in inside)
        entries = available(REP,t,boundary)
        neg = next(m[3] for m in entries if m[0]==REP and m[2]==dimers)
        const = []
        for full, _, _, polynomial_, _, _ in entries:
            if full == REP:
                continue
            a,b,c = polynomial_
            assert a > 0 and b == c == 0
            const.append(a)
        ceilings.append(str(Fraction(neg[0]+sum(sorted(const,reverse=True)[:31]),-neg[1])))
    assert max(map(Fraction,ceilings)) == 3103
    return ceilings


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    dst = parser.parse_args().output
    survivors, bad = audit_masks()
    groups, thresholds = build()
    audit = dict(masks_checked=survivors, negative_slope_masks=bad,
                 full_bag_polynomial=polynomial(ALL), groups=len(groups),
                 group_thresholds=thresholds, obstruction_by_plaquette=obstruction())
    (dst/'submission').mkdir(parents=True,exist_ok=True)
    (dst/'submission'/'weights.json').write_text(
        json.dumps({'merges': groups}, separators=(',', ':')) + '\n')
    (dst/'audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    print(json.dumps(audit,sort_keys=True))


if __name__ == '__main__':
    main()
