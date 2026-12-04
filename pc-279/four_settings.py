"""Prove the four-row, unbounded-column Grothendieck bound by exact arithmetic."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from pathlib import Path

SIGNS = ((1,)+three for three in product((1,-1), repeat=3))
SIGNS = tuple(SIGNS)
PAIRS = tuple(tuple(1 if k==i else z if k==j else 0 for k in range(4))
              for i,j in combinations(range(4), 2) for z in (1,-1))
RAYS = PAIRS+SIGNS
ACTION = set()
for permutation in permutations(range(4)):
    for flip in SIGNS:
        image = []
        for r in RAYS:
            row = tuple(r[j]*flip[j] for j in permutation)
            if next(x for x in row if x) < 0:
                row = tuple(-x for x in row)
            image.append(RAYS.index(row))
        ACTION.add(tuple(image))
ACTION = tuple(sorted(ACTION))
COEFF = tuple(tuple(abs(sum(x*y for x,y in zip(s,r))) for r in RAYS) for s in SIGNS)


def solve(rows):
    """Integer fraction-free elimination and rational back-substitution for Ax=1."""
    n = len(rows)
    a = [list(row)+[1] for row in rows]
    previous = 1
    for col in range(n):
        pivot = next((i for i in range(col,n) if a[i][col]), None)
        if pivot is None:
            return None
        a[col],a[pivot] = a[pivot],a[col]
        p = a[col][col]
        for i in range(col+1,n):
            c = a[i][col]
            for j in range(col+1,n+1):
                num = p*a[i][j]-c*a[col][j]
                assert num % previous == 0
                a[i][j] = num//previous
            a[i][col] = 0
        previous = p
    x = [F(0)]*n
    for i in reversed(range(n)):
        x[i] = (a[i][-1]-sum(a[i][j]*x[j] for j in range(i+1,n)))/F(a[i][i])
    return tuple(x)


def enumerate_vertices():
    vertices, basis_count, support_count = set(),0,0
    for k in range(1,9):
        visited = set()
        active_sets = list(combinations(range(8),k))
        for support in combinations(range(20),k):
            if support in visited:
                continue
            support_count += 1
            stabilizer = []
            for image in ACTION:
                s = tuple(image[i] for i in support)
                orbit_support = tuple(sorted(s))
                visited.add(orbit_support)
                if orbit_support == support:
                    stabilizer.append(s)
            rows = [tuple(row[i] for i in support) for row in COEFF]
            for active in active_sets:
                basis_count += 1
                x = solve([rows[i] for i in active])
                if x is None or min(x)<=0:
                    continue
                if any(sum(a*b for a,b in zip(row,x))>1 for row in rows):
                    continue
                canonical = min(tuple(sorted(zip(s,x))) for s in stabilizer)
                vertices.add(canonical)
    return vertices,basis_count,support_count


def determinant(a):
    if not a:
        return F(1)
    return sum((-1)**j*a[0][j]*determinant([r[:j]+r[j+1:] for r in a[1:]])
               for j in range(len(a)))


def check_upper_cert(cert):
    v = tuple((i,F(w,cert['denominator'])) for i,w in cert['terms'])
    h = list(map(F,cert['h']))
    diagonal = list(map(F,cert['diagonal']))
    assert min(h)>0 and min(diagonal)>=0 and len(diagonal)==4 and len(h)==len(v)
    slack = [[(diagonal[i] if i==j else F(0))-
              sum(y*RAYS[r][i]*RAYS[r][j]/scale for (r,y),scale in zip(v,h))
              for j in range(4)] for i in range(4)]
    for k in range(1,5):
        for ix in combinations(range(4),k):
            assert determinant([[slack[i][j] for j in ix] for i in ix])>=0
    squared = sum(y*scale for (r,y),scale in zip(v,h))*sum(diagonal)
    assert squared<=2
    return v, squared


if __name__ == '__main__':
    assert len(ACTION)==192
    vertices, bases, supports = enumerate_vertices()
    certificates = json.loads((Path(__file__).parent/'vertex_certificates.json').read_text())
    values = dict(check_upper_cert(c) for c in certificates)
    assert len(values)==len(certificates) and vertices==set(values)
    print(f'{supports} support orbits; {bases} exact active-set systems; {len(values)} nonzero vertex orbits')
    print('orbits by support size:', dict(sorted(Counter(map(len,vertices)).items())))
    print(f'{sum(z==2 for z in values.values())} upper certificates attain squared bound 2; others strictly below')
    print('Four Alice settings, arbitrary Bob settings: ratio <= sqrt(2), sharp in dimensions >= 2; dimension 1 gives 1.')
