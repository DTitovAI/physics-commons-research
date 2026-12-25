"""Deterministic checks of special cases and constants, using exact arithmetic."""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations

def rank(rows):
    pivots = {}
    for a in rows:
        a = list(map(F, a))
        for j in range(len(a)):
            v = a[j]
            if not v:
                continue
            if j not in pivots:
                pivots[j] = [x / v for x in a]
                break
            a = [x - v*y for x, y in zip(a, pivots[j])]
    return len(pivots)

def simplex(d, m):
    n = d + m - 1
    e = [tuple(int(i == j) for i in range(n)) for j in range(n+1)]
    labels = {tuple(x-y for x, y in zip(v[d:], w[d:]))
              for v in e[d:] for w in e[d:]}
    assert len(labels) == 1+m*(m-1)
    normals = []
    for v,w in combinations(e, 2):
        k = tuple(x-y for x,y in zip(v,w))
        assert k[d:] in labels
        # J=(I+11^t)/2 takes positive integer values on nonzero integer k.
        assert sum(x*x for x in k)+sum(k)**2 == 2
        normals.append([k[i]*k[j]*(1+(i!=j))
                        for i in range(n) for j in range(i,n)])
    assert rank(normals) == n*(n+1)//2

def translate_test():
    # Q=16, H has diagonal -3, off diagonal -7/2.
    for a,b in [(0,0),(10**4,-10**7),(-343,74)]:
        c = (F(1,2)+a, F(-1,2)+b)
        def active(c):
            out = set()
            for i,j in ((1,0),(0,1),(1,-1)):
                u = c[0]*i+c[1]*j
                h = -3*(i*i+j*j)-7*i*j
                z = (-u)//1
                t = [(16*(n+u)**2+h,n) for n in (z,z+1)]
                assert min(v for v,n in t) == 1
                out.update((n,i,j) for v,n in t if v==1)
            return out
        orig = active(c)
        reduced = active((c[0]-a,c[1]-b))
        assert len(orig) == len(reduced) == 5
        assert {(n+a*i+b*j,i,j) for n,i,j in orig} == reduced
        assert max(abs(n) for n,i,j in reduced) == 1
        if a or b:
            assert max(abs(n) for n,i,j in orig)>2
    assert 16*(F(1,2)**2)-3 == 1
    assert 16*0+1 == 1

def main():
    s = F(0)
    for i in range(1,121):
        s = F(4,3)*s+F(1,4)
        assert s == F(4,3)**(i-1)-F(3,4)
        assert F(4,3)**(i-1)*F(3,2)**(2*i-2) == 3**(i-1)
        r = isqrt(3**(i-1)-1)+1
        assert (r-1)**2 < 3**(i-1) <= r*r
    print("Prefix sum and squared coordinate bounds through dimension 120: OK")
    for d in range(1,7):
        for m in range(1,7):
            simplex(d,m)
    print("36 simplex contact systems including m=1 and d=1: full rank")
    translate_test()
    print("Indefinite Schur term, three labels, large independent shifts: OK")
    # A diagonal form with an arbitrarily long axis has only two shortest
    # contacts. This checks the possibility of slack directions on a face.
    for H in [2, 10**4, 10**60]:
        assert {(x,y) for x in [-1,0,1] for y in [-1,0,1]
                if x*x+H*y*y == 1} == {(-1,0),(1,0)}
    print("Anisotropic nonvertex cases: OK")

if __name__ == "__main__":
    assert __debug__
    main()
