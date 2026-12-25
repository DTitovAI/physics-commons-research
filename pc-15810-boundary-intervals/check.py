"""Exact small-rectangle checks. Use python3 -I -B check.py with assertions enabled."""
from fractions import Fraction as F
from itertools import product, combinations

assert __debug__
t = F(1, 11)

def th(k):
    if k < 0:
        return -th(-k)
    return F(6**k - 5**k, 6**k + 5**k)

a = (th(6)-th(4))/2
v = 1-th(6)**2
assert th(1) == t and (1-6*t)/4 == F(5,44)
assert min((th(i+1)-th(i-1))/2 for i in range(-5,6)) == a
assert max((th(i+1)-th(i-1))/2 for i in range(-5,6)) == t
assert min(1-th(i)**2 for i in range(-6,7)) == v

def rank(rows):
    pivots = {}
    for z in rows:
        while z:
            i = z.bit_length()
            if i not in pivots:
                pivots[i] = z
                break
            z ^= pivots[i]
    return len(pivots)

def rectangle(w,h):
    sites = list(product(range(w),range(h)))
    edges = [(x,y,dx,dy) for x,y in sites for dx,dy in ((1,0),(0,1))
             if x+dx < w and y+dy < h]
    n = len(edges)
    k = (h-1)//2
    def port(x,y,dx,dy):
        e = (x,y,dx,dy)
        if e in edges:
            return edges.index(e)
        if dy == 0 and y == k:
            return n if x == -1 else n+1
        return n+2
    legs = [(port(x-1,y,1,0),port(x,y,1,0),port(x,y-1,0,1),port(x,y,0,1))
            for x,y in sites]
    inc = [sum(1 << i for i in row if i < n) for row in legs]
    faces = [sum(1 << edges.index(e) for e in
                 [(x,y,1,0),(x,y,0,1),(x+1,y,0,1),(x,y+1,1,0)])
             for x,y in sites if x+1<w and y+1<h]
    assert rank(inc) == w*h-1 and rank(faces) == n-rank(inc)
    assert all(bin(f&r).count('1')%2==0 for f in faces for r in inc)
    assert all(any(f>>i & 1 for f in faces) for i in range(n))
    for mode in ('all', 'crossed'):
        pairs = [e for q in legs for e in (list(combinations(q,2)) if mode=='all'
                                             else [q[:2],q[2:]])]
        # Multiplying every Ising bond weight by the same factor gives 6 or 5.
        W = [6**j * 5**(len(pairs)-j) for j in range(len(pairs)+1)]
        P = {}
        for x,y in product((0,1),repeat=2):
            s = 0
            for bits in product((0,1),repeat=n):
                b = bits+(x,y,1)
                s += W[sum(b[i]==b[j] for i,j in pairs)]
            P[x,y] = s
        D,E = P[0,0]*P[1,1], P[0,1]*P[1,0]
        cov = F(4*(D-E), sum(P.values())**2)
        assert cov > 0
        if mode == 'all':
            assert cov >= v*a**w
            print(w,h,'Ising covariance',cov,'parity multiplicity',2**len(faces))
        else:
            assert cov == t**w
            assert F(D,E)==((1+t**w)/(1-t**w))**2
for shape in [(2,2),(2,3),(3,2),(2,4),(3,3)]:
    rectangle(*shape)
for w in range(2,11):
    for h in (w,w*w,2**(w*w)):
        k = (h-1)//2
        assert min(w+1+2*k,w+1+2*(h-1-k)) >= h-1
print('square gaps at least', (1-6*t)/4, 'and', (1-6*t)/8, 'in the stacked model')
print('Exact finite tests passed.')
