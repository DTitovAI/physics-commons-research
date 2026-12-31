"""Finite diagnostics for the graphical argument. Only Python standard library."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import comb, sqrt

# Three sites. Low three bits encode plus spins. The upper bits are
# open edges oriented from i to i+1, one edge in the cell of i.
D = range(64)
cells = range(3)
def bit(x, i):
    return (x >> i) & 1
def setbit(x, i, val):
    return (x & ~(1 << i)) | (int(val) << i)
def heat(h):
    # beta = log(2)/2
    return 1 / (1 + F(2) ** (-h))
def field(x, i):
    a, b = (i-1) % 3, (i+1) % 3
    return (2*bit(x,a)-1)*bit(x,3+a) + (2*bit(x,b)-1)*bit(x,3+i)
thresholds = [F(0)] + [heat(i) for i in range(-2, 3)] + [F(1)]
marks = [(a+b)/2 for a,b in zip(thresholds, thresholds[1:])]
spins = [tuple(setbit(x,i,u < heat(field(x,i))) for x in D)
         for i in cells for u in marks]
edges = [tuple(setbit(x,i+3,b) for x in D) for i in cells for b in [0,1]]
maps = spins + edges
def compose(g, f):
    return tuple(g[y] for y in f)
@lru_cache(None)
def support(f):
    out = []
    for i in cells:
        mask = 9 << i
        out.append(frozenset(j for j in cells if any(
            (f[x] ^ f[x ^ (1 << k)]) & mask
            for k in [j, j+3] for x in D if not bit(x,k))))
        assert bool(out[-1]) == (len({y & mask for y in f}) > 1)
    return tuple(out)
def check(g, f):
    z = compose(g,f)
    gi, fi = support(g), support(f)
    for i, chain in enumerate(support(z)):
        assert chain <= frozenset().union(*(fi[j] for j in gi[i]))
    return z
def main():
    assert len(set(maps)) == len(maps)
    triples = 0
    for f,g in product(maps, repeat=2):
        fg = check(g, f)
        for h in maps:
            assert check(h, fg) == compose(compose(h,g), f)
            triples += 1
    print("Single-update maps:",len(maps),"ordered triples:",triples)
    # A direct test of the order issue.
    common = [(x,y) for x in D for y in D if x >> 3 == y >> 3 and x & ~y == 0]
    for f in maps:
        assert all((f[x] & ~f[y]) == 0 for x,y in common)
    assert any(f[x] & ~f[y] for f in spins for x in D for y in D if x & ~y == 0)
    print("Shared-bond ordered pairs per map:", len(common),
          "joint monotonicity counterexample found")
    # Overwrite each bond once, then allow any two updates.
    cases = 0
    for j,k,m in product([0,1],repeat=3):
        f = compose(edges[4+m], compose(edges[2+k], edges[j]))
        for g,h in product(maps,repeat=2):
            w = compose(h,compose(g,f))
            for x in D:
                assert w[0] & ~w[x] == 0 and w[x] & ~w[7] == 0
            cases += 1
    print("Sandwich checks after full refresh:",cases)
    # TV and affinity for replicated binary experiments by binomial counts.
    total = 0
    for i,j in product(range(9),repeat=2):
        p,q = F(i,8),F(j,8)
        affinity = sqrt(p*q)+sqrt((1-p)*(1-q))
        for m in [1,2,5,10,25]:
            def dist(v):
                return [comb(m,k)*v**k*(1-v)**(m-k) for k in range(m+1)]
            pairs = list(zip(dist(p),dist(q)))
            a = sum(sqrt(x*y) for x,y in pairs)
            tv = float(sum(abs(x-y) for x,y in pairs)/2)
            assert abs(a-affinity**m) < 1e-12
            assert 1-tv <= a+1e-12 and tv**2 <= 2*(1-a)+1e-12
            total += 1
    print("Replicated affinity comparisons (tolerance 1e-12):",total)
if __name__ == '__main__':
    main()
