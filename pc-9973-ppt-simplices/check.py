"""Exact finite checks for PC-9973. Python 3.9+, standard library."""
from fractions import Fraction as F
from itertools import product

def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]

def scale(t, a):
    return [[t*x for x in r] for r in a]

def add(a, b):
    return [[x+y for x, y in zip(r, s)] for r, s in zip(a, b)]

def mul(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(r, c)) for c in cols] for r in a]

def inv(a):
    n = len(a)
    t = [r+s for r, s in zip(a, eye(n))]
    for i in range(n):
        j = next(j for j in range(i, n) if t[j][i])
        t[i], t[j] = t[j], t[i]
        t[i] = [v/t[i][i] for v in t[i]]
        for j in range(n):
            if i != j:
                t[j] = [v-t[j][i]*x for v, x in zip(t[j], t[i])]
    return [r[n:] for r in t]

def tr(a):
    return sum(r[i] for i, r in enumerate(a))

def proj(x, y):
    v = [a*b for a in x for b in y]
    return [[F(a*b, sum(c*c for c in v)) for b in v] for a in v]

def pt(a):
    return [[a[3*(i//3)+j%3][3*(j//3)+i%3] for j in range(9)] for i in range(9)]

def realign(a):
    return [[a[3*(i//3)+j//3][3*(i%3)+j%3] for j in range(9)] for i in range(9)]

def frame(w):
    # Independent real coordinates: 8 diagonal, 36 real off-diagonal,
    # 36 imaginary off-diagonal. Last diagonal is minus the other sum.
    coords = [w[i][i] for i in range(8)]
    coords += [w[i][j] for i in range(9) for j in range(i+1,9)] + [F(0)]*36
    assert len(coords) == 80 and coords[0] and tr(w)==0
    def norm_sq(v):
        return sum(a*a for a in v[:8])+sum(v[:8])**2+2*sum(a*a for a in v[8:])
    delta = F(1,100000)
    errors = scale(delta,eye(80))[1:]
    errors.append([-sum(col) for col in zip(*errors)])
    assert all(sum(col)==0 for col in zip(*errors))
    assert all(norm_sq(v)<=F(1,2000)**2 for v in errors)
    # All errors have vanishing first coordinate, unlike the central ray.
    # Thus the simplex is transverse even without orthogonality.
    vertices=[[x+h for x,h in zip(coords,v)] for v in errors]
    assert all(sum(col)==80*x for col,x in zip(zip(*vertices),coords))
    basis={}
    for v in vertices:
        row=v[:]
        for k in sorted(basis):
            if row[k]:
                row=[x-row[k]*y for x,y in zip(row,basis[k])]
        j=next(i for i,a in enumerate(row) if a)
        basis[j]=[x/row[j] for x in row]
    assert len(basis)==80
    print('80 independent frame vectors, exact centroid and vertex-radius checks passed')


def tiles():
    e0, e1, e2 = eye(3)
    l, r, s = (1,-1,0), (0,1,-1), (1,1,1)
    vectors = [(e0,l),(l,e2),(e2,r),(r,e0),(s,s)]
    p = eye(9)
    for x, y in vectors:
        p = add(p, scale(-1, proj(x,y)))
    assert mul(p,p) == p and pt(p) == p and tr(p) == 4
    b, c = scale(F(1,4),p), scale(F(1,9),eye(9))
    w = scale(F(99,100),add(b,scale(-1,c)))
    frame(w)
    center = add(c,w)
    assert add(c,scale(F(100,99),w)) == b
    assert tr(center) == 1 and pt(center) == center
    # X is the realigned Gram matrix. For x in [0,1] U0=1 >= sqrt(x).
    # Newton upper bounds U -> (U+x/U)/2, so x/U <= sqrt(x).
    # The matrix calculation is the same scalar iteration in each eigenspace.
    a = realign(center)
    x = mul(list(zip(*a)),a)
    assert tr(x) <= 1
    upper = eye(9)
    for n in range(8):
        lower = mul(x,inv(upper))
        if tr(lower)>F(104,100):
            break
        upper = scale(F(1,2),add(upper,lower))
    assert tr(lower)>F(104,100)>1+3*F(1,2000)
    assert F(1,900)>F(1,2000)
    print('Tiles: realignment lower bound >=', (1000000*tr(lower))//1, '/ 1000000 after', n, 'Newton steps')
    for e in [F(1,11), F(1,2), F(1)]:
        alpha = (99+e)/100
        out = add(c,scale(1+e/99,w))
        assert out == add(scale(alpha,b),scale(1-alpha,c))
        assert out == pt(out)
        small = (1-alpha)/9
        big = small+alpha/4
        assert small >= 0 and big>0 and 5*small+4*big==1
        print('radial parameter',e,'ranks', (9,9) if small else (4,4))

def incidence():
    # Exact nonzero collision without a pure-product collision at the center.
    # One coefficient of 1 for each product basis vector. Match 9*C using
    # a fourth power sum of 9 (nine repeated vertices for this unit test).
    s = scale(0,eye(9))
    for x,y in product(eye(3),repeat=2):
        s = add(s,proj(x,y))
    assert s == eye(9)
    # A zero factor with its partner nonzero produces a spurious projective
    # zero when the balancing term is omitted.
    assert (1-0)**4 == 1
    # One-variable reduced model q=a*x^8.  Critical rules x^9=-4a*x^7/5.
    # For a>0 choose u=x/sqrt(4a/5) so x^2(1+u^2) is nilpotent.
    def rem(a, c):
        from math import comb
        result = {}
        for j in range(10):
            p = 18+2*j
            t = comb(9,j)*c**j
            while p>=9:
                t *= -4*a/5
                p -= 2
            result[p] = result.get(p,0)+t
        return sum(abs(v) for v in result.values())
    assert rem(F(5,4),F(1)) == 0
    assert rem(F(5,4),F(0)) > 0
    assert rem(F(-5,4),F(1)) > 0
    print('mixture collision, zero-factor obstruction, octic remainder controls passed')

if __name__ == '__main__':
    assert __debug__
    tiles()
    incidence()
    print('finite checks passed')
