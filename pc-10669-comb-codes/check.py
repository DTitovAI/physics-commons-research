"""Finite regression tests for the product proof. Python >= 3.9."""
from itertools import product, combinations
from random import Random

assert __debug__


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length()
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


def bits(mask):
    while mask:
        t = mask & -mask
        yield t.bit_length()-1
        mask -= t


def connected(members, adj):
    # Restricted graph, with no outside qubits used as shortcuts.
    seen = members & -members
    while True:
        old = seen
        for i in bits(old):
            seen |= members & adj[i]
        if seen == old:
            return seen == members


def run(m,k):
    N = 2**m
    b = [(i,(i+1)%N) for i in range(N)]
    V = N
    for i in range(N):
        root = i
        for _ in range((i+1) & -(i+1)):
            b.append((root,V))
            root = V
            V += 1
    assert len(b)==V==N*(m+4)//2
    factors = [b]*k + ([[(0,1)]] if k==1 else [])
    sizes = [V]*k + ([2] if k==1 else [])
    def words(skip):
        return product(*(range(1 if j in skip else size)
                         for j,size in enumerate(sizes)))
    def setat(v,i,x):
        return v[:i]+(x,)+v[i+1:]
    stars = {v:0 for v in words(())}
    edges = {}
    for i,graph in enumerate(factors):
        for v in words([i]):
            for e,(x,y) in enumerate(graph):
                bit = 1<<len(edges)
                edges[i,v,e] = bit
                for end in (x,y):
                    stars[setat(v,i,end)] |= bit
    n = len(edges)
    assert n==(3*V if k==1 else k*V**k)
    xs = list(stars.values())
    zs = []
    for i,j in combinations(range(len(factors)),2):
        for v in words((i,j)):
            for e,(x,y) in enumerate(factors[i]):
                for f,(a,c) in enumerate(factors[j]):
                    zs.append(edges[i,setat(v,j,a),e] | edges[i,setat(v,j,c),e] |
                              edges[j,setat(v,i,x),f] | edges[j,setat(v,i,y),f])
    vertex = [[] for _ in range(n)]
    for j,x in enumerate(xs):
        for i in bits(x):
            vertex[i].append(j)
    for z in zs:
        corners = [v for i in bits(z) for v in vertex[i]]
        assert len(corners)==8 and all(corners.count(v)==2 for v in corners)
    assert n-rank(xs)-rank(zs)==k
    zero = (0,)*len(factors)
    cuts,loops = [],[]
    for i in range(k):
        cuts.append(sum(edges[i,v,0] for v in words([i])))
        loops.append(sum(edges[i,zero,t] for t in range(N)))
    assert all(bin(c&l).count('1')==int(i==j)
               for i,c in enumerate(cuts) for j,l in enumerate(loops))
    assert all(bin(x&z).count('1')%2==0 for x in cuts for z in zs)
    assert all(bin(x&z).count('1')%2==0 for x in xs for z in loops)
    assert min(bin(z).count('1') for z in loops+cuts)==(2 if k==1 else N)
    if n<=300:
        # Direct distance by exhaustion of pure errors below the predicted distance.
        for checks,probes in ((xs,cuts),(zs,loops)):
            syn = [sum(((x>>i)&1)<<j for j,x in enumerate(checks+probes)) for i in range(n)]
            low = (1<<len(checks))-1
            for w in range(1,2 if k==1 else N):
                for s in combinations(syn,w):
                    mask = 0
                    for v in s:
                        mask ^= v
                    assert mask==0 or mask & low
    # Generate mixed, redundant lists by invertible row additions.
    checks = xs+[z<<n for z in zs]
    rng = Random(1000*m+k)
    for _ in range(4):
        for _ in range(len(checks)):
            i,j = rng.sample(range(len(checks)),2)
            checks[i] ^= checks[j]
        assert rank(checks)==n-k
        masks = [(s | (s>>n)) & ((1<<n)-1) for s in checks]
        adj = [0]*n
        for mask in masks:
            for i in bits(mask):
                adj[i] |= mask
        assert all(connected(z,adj) for z in zs)
    print('N',N,'k',k,'qubits',n,'squares',len(zs),'logical',n-rank(checks),
          'four mixed generating lists OK')


if __name__=='__main__':
    for pair in [(2,1),(3,1),(2,2),(3,2),(2,3)]:
        run(*pair)
