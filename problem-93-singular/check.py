"""Rational certificate for the unrestricted one-fifth cap and auxiliary-block test.
Python 3.9+, standard library.  All finite enumeration and polynomials generated here.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb, lcm

if not __debug__:
    raise RuntimeError("Enable assertions")

OCC = [(i, j, 3-i-j) for i in range(4) for j in range(4-i)]
UNIT = (1, 1, 1)


def det(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3])
               for i in range(3))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def simplex_section():
    # The three occupation means already impose unit mass.
    out = set()
    for i,j,k in combinations(range(10),3):
        a,b,c = OCC[i],OCC[j],OCC[k]
        d = det(a,b,c)
        if not d:
            continue
        v = [F(0)]*10
        v[i],v[j],v[k] = (F(det(UNIT,b,c),d), F(det(a,UNIT,c),d),
                          F(det(a,b,UNIT),d))
        if min(v) >= 0:
            out.add(tuple(v))
    return out


def vertices():
    # Keep every crossing vertex pair, not just edges. Eliminate nonvertices
    # by the rank of tight constraints, with exact arithmetic.
    vs = simplex_section()
    cuts = []
    for j in range(3):
        cuts.append(([int(t[j]==3) for t in OCC], F(2,9)))
        cuts.append(([t[j]*(t[j]-1) for t in OCC], F(4,3)))
    old = []
    for h,c in cuts:
        d = {v:dot(v,h)-c for v in vs}
        keep = {v for v in vs if d[v] <= 0}
        old.append((h,c))
        # An edge has at least six independent previous active inequalities
        # in addition to the three equations. Count only to reject impossible edges.
        masks = {v:tuple(x==0 for x in v)+tuple(dot(v,f)==b for f,b in old[:-1]) for v in vs}
        for v in vs:
            if d[v] <= 0:
                continue
            for w in vs:
                if d[w] >= 0 or sum(x and y for x,y in zip(masks[v],masks[w])) < 6:
                    continue
                p = tuple((d[v]*y-d[w]*x)/(d[v]-d[w]) for x,y in zip(v,w))
                support = [j for j,x in enumerate(p) if x]
                eq = list(zip(*OCC)) + [f for f,b in old if dot(p,f)==b]
                rows = [[F(row[j]) for j in support] for row in eq]
                for n in range(len(support)):
                    if not any(row[n] for row in rows):
                        break
                    pivot = next(row for row in rows if row[n])
                    rows.remove(pivot)
                    rows = [[x*pivot[n]-y*row[n] for x,y in zip(row,pivot)] for row in rows]
                else:
                    keep.add(p)
        vs = keep
    for v in vs:
        assert min(v)>=0 and sum(v)==1
        assert all(dot(row,v)==1 for row in zip(*OCC))
        assert all(dot(f,v)<=b for f,b in cuts)
    assert len(vs)==78
    return sorted(vs)


def gap(v,k):
    # Substitute b=a*t. Dictionary indexed by (power of a, power of t).
    r = {(0,0):F(2,5), (1,0):F(-1,5),(1,1):F(-1,5)}
    for w,(i,j,l) in zip(v,OCC):
        w *= 2*(1+F(12,25)*k)
        if i==3:
            w /= 1+k
        for u,h,sign in ((0,0,-1),(1,0,1),(1,1,1),(2,1,-1)):
            pair = (j+l+u,l+h)
            r[pair] = r.get(pair,0)+sign*w
    return r


def basis(n,left,right):
    # i-th degree-n Bernstein coefficient of x^j, x in [left,right].
    return [[sum(F(comb(i,h)*comb(n-i,j-h),comb(n,j))*left**(j-h)*right**h
                 for h in range(max(0,j+i-n),min(j,i)+1))
             for j in range(n+1)] for i in range(n+1)]


def integer_table(polynomial,lo,hi):
    a,t = basis(5,lo,hi),basis(4,F(0),F(1))
    table = [[sum(x*c[i]*d[j] for (i,j),x in polynomial.items())
              for d in t] for c in a]
    den = lcm(*(x.denominator for row in table for x in row))
    return [[int(x*den) for x in row] for row in table]


def split(rows):
    # de Casteljau bisection with common positive scale 2^degree
    left,right = [],[]
    while rows:
        scale = 1 << (len(rows)-1)
        left.append([x*scale for x in rows[0]])
        right.append([x*scale for x in rows[-1]])
        rows = [[x+y for x,y in zip(c,d)] for c,d in zip(rows,rows[1:])]
    return left,right[::-1]


def certify(rows,depth=0):
    if min(map(min,rows))>=0:
        return (1,depth)
    assert depth < 24
    a,b = split(list(zip(*rows)))
    n,h = certify(a,depth+1)
    m,j = certify(b,depth+1)
    return n+m,max(h,j)


def frontier():
    # Exact positive-basis expansion for the small-product exclusion.
    poly = [17,99,-189,81]
    coeff = [-2*sum(x*y for i,x in enumerate(poly) for j,y in enumerate(poly)
                    if i+j==h) for h in range(7)]
    coeff[0] += 2*289
    coeff[1] += 2*6144-3*289
    coeff[2] -= 3*6144
    B = [sum(coeff[i]*3**(6-i)*comb(6-i,j-i) for i in range(j+1)) for j in range(7)]
    assert min(B)>=0
    cap = F(1,4)+F(17,128)**2
    assert cap**2 < F(2,27)
    print("positive-basis numerators",B)
    print("amplitude",cap,"probability",cap**2,"gap",F(2,27)-cap**2)


if __name__=="__main__":
    vs = vertices()
    print("occupation vertices",len(vs))
    for lo,hi,k in [(F(0),F(3,8),F(1,3)),(F(3,8),F(1),F(1,7))]:
        boxes = [certify(integer_table(gap(v,k),lo,hi)) for v in vs]
        print("a",lo,hi,"penalty",k,"leaves",sum(n for n,d in boxes),
              "maximum depth",max(d for n,d in boxes))
    print("unrestricted probability <= 1/5")
    frontier()
