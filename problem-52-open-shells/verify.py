"""Rebuild the hydrogenic matrices and certify charge thresholds with rationals."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement
from math import isqrt
import json
from pathlib import Path

from moments import basis, signature, embedded_entry, determinant_entry, add, clean
from channels import partition
from pair_floor import pair_tests, floor, excitation, sectors, distance

SCALE = 10**16


def log_series(x):
    y = (x-1)/(x+1)
    assert F(0) <= y <= F(1, 3)
    count = 38
    lo = 2*sum((y**(2*i+1)/(2*i+1) for i in range(count)), F(0))
    err = 2*y**(2*count+1)/((2*count+1)*(1-y*y))
    return lo, lo+err


@lru_cache(None)
def prime_log(p):
    k = p.bit_length()-1
    l2, u2 = log_series(F(2))
    lo, hi = log_series(F(p, 2**k))
    return lo+k*l2, hi+k*u2


def rounded(expr):
    lo = hi = expr.get(1, F(0))
    for p, c in expr.items():
        if p == 1:
            continue
        lower, upper = prime_log(p)
        if c < 0:
            lower, upper = upper, lower
        lo += c*lower
        hi += c*upper
    middle = (lo+hi)*SCALE/2
    result = F(round(middle), SCALE)
    assert result-F(1,SCALE) <= lo <= hi <= result+F(1,SCALE)
    return result


def positive(matrix):
    """Exact positive-definite test by successive scalar Schur complements."""
    a = [row[:] for row in matrix]
    for i in range(len(a)):
        pivot = a[i][i]
        assert pivot > 0, ("nonpositive pivot", i, pivot)
        for j in range(i+1,len(a)):
            for k in range(j,len(a)):
                a[j][k] -= a[i][j]*a[i][k]/pivot


def enclosed_root(n):
    scale = 10**12
    a = isqrt(n*scale**2)
    return F(a,scale), F(a+1,scale)


def first_order():
    """Table 15/16 of Friesecke and Goddard, ground eigenvalue p_N."""
    result = {2: F(5,8), 3: F(5965,5832), 7: F(2437421,559872),
              8: F(4754911,839808), 9: F(11982943,1679616), 10: F(2455271,279936)}
    intervals = {n:(p,p) for n,p in result.items()}
    for n,a,b,c,d in ((4,2813231,5,1509308377,1679616),
                      (5,16493659,1,733174301809,6718464),
                      (6,3*3806107,1,221876564389,3359232)):
        lo, hi = enclosed_root(c)
        intervals[n] = (F(a-b*hi,d), F(a-b*lo,d))
    return intervals


def blocks(n):
    groups = defaultdict(list)
    for det in basis(n):
        groups[signature(det)].append(det)
    for dets in groups.values():
        d = len(dets)
        a = [[F(0)]*d for _ in dets]
        m = [[F(0)]*d for _ in dets]
        for i,j in combinations_with_replacement(range(d),2):
            w, square = embedded_entry(dets[i],dets[j])
            if n <= 4:
                assert (w,square) == determinant_entry(dets[i],dets[j])
            a[i][j] = a[j][i] = w
            m[i][j] = m[j][i] = rounded(square)
        yield dets, a, m


def mat_square(a):
    return [[sum(a[i][k]*a[k][j] for k in range(len(a))) for j in range(len(a))]
            for i in range(len(a))]


WEIGHTS = (F(35,100),F(14,100),F(8,100))


def resolved(n):
    """Build all excitation-channel matrices, and verify closure entry by entry."""
    output = []
    for dets,a,_ in blocks(n):
        d = len(dets)
        a2 = mat_square(a)
        parts = {}
        for i,j in combinations_with_replacement(range(d),2):
            _,square = embedded_entry(dets[i],dets[j])
            residual = dict(square)
            add(residual, {1:-a2[i][j]})
            for k,term in partition(dets[i],dets[j]).items():
                add(residual,term,-1)
                if k not in parts:
                    parts[k]=[[F(0)]*d for _ in dets]
                parts[k][i][j] = parts[k][j][i] = rounded(term)
            assert not clean(residual), ("Excitation channels fail to sum to the variance",n,i,j)
        c = floor(n,0,0,WEIGHTS)
        b = [[v-(c if i==j else 0) for j,v in enumerate(row)] for i,row in enumerate(a)]
        positive(b)
        output.append((b,mat_square(b),parts))
    return output


def check_resolved(n,z,s,rows):
    c = floor(n,0,0,WEIGHTS)
    dsector = {k: z*excitation(*k)+floor(n,*k,WEIGHTS) for k in sectors(n)}
    assert s>c and min(dsector.values())>s
    for b,b2,parts in rows[n]:
        d = len(b)
        cert = [[b2[i][j]-(s-c)*b[i][j] for j in range(d)] for i in range(d)]
        for k,r in parts.items():
            weight = (s-c)/(dsector[k]-s)
            for i in range(d):
                for j in range(i,d):
                    cert[i][j] -= weight*(r[i][j]+(F(d,SCALE) if i==j else 0))
        positive(cert)


def lower_check(n, z, s, rows):
    gap = F(3,8) if n == 2 else F(5,72)
    t = z*gap
    assert 0<s<t
    for dets,a,m in rows[n]:
        d = len(dets)
        a2 = mat_square(a)
        # M2 is bounded above by the rounded matrix plus d/SCALE I.
        certificate = [[t*a2[i][j]-s*(t-s)*a[i][j]-s*m[i][j]-
                        (s*F(d,SCALE) if i==j else 0) for j in range(d)] for i in range(d)]
        positive(certificate)


def main():
    p = first_order()
    rows = {n:list(blocks(n)) for n in range(2,11)}
    assert rows[2][0][1][0][0] == F(5,8)
    assert abs(rows[2][0][2][0][0]-F(2,3))<=F(1,SCALE)
    # Rational witnesses are rounded down independently of the positivity check.
    targets = {
        3:(64,613415,1434425), 4:(77,952818,2167652),
        5:(136,1509438,3146717), 6:(183,2276354,4241482),
        7:(204,3193543,5513653), 8:(323,4300476,7023368), 9:(419,5606375,8662546),
    }
    for n,(z,l,r) in targets.items():
        s0,s1=F(l,10**6),F(r,10**6)
        lower_check(n-1,z,s0,rows)
        lower_check(n+1,z,s1,rows)
        margin = s0+s1-2*p[n][1]
        assert margin > 0
        print(f"N={n}: Z >= {z},  D_N/Z > {int(margin*10**9)}/10^9")

    assert distance((0,0),(0,0)) == F(35,16)
    for cert in pair_tests(WEIGHTS):
        positive(cert)
    print("Pairwise comparison on all 45 internal two-electron states verified.")
    rows = {n:resolved(n) for n in range(2,11)}
    slopes = json.loads(Path(__file__).with_name("slopes.json").read_text())
    assert set(map(int,slopes)) == set(range(3,10))
    for key,values in slopes.items():
        n = int(key)
        first,last = values[0][0],values[-1][0]
        assert [z for z,_,_ in values] == list(range(first,last+1))
        minmargin = None
        for z,l,r in values:
            s0,s1=F(l,10**7),F(r,10**7)
            check_resolved(n-1,z,s0,rows)
            check_resolved(n+1,z,s1,rows)
            upper = p[n][1]
            if z < last:
                sigma=1+F(n-2,8)
                assert upper/(2*sigma)<z
                upper -= p[n][0]**2/(4*sigma*z)
            margin=s0+s1-2*upper
            assert margin>0, (n,z,margin)
            minmargin = margin if minmargin is None else min(minmargin,margin)
        print(f"N={n}: verified all integers Z >= {first}; infinite real tail Z >= {last}; "
              f"D_N/Z > {int(minmargin*10**9)}/10^9.")


if __name__ == "__main__":
    main()
