"""Finite square lattice checks. No scaling or universality conclusion."""
from collections import defaultdict
from itertools import product, combinations
from math import log, sqrt, exp, isclose

def square(n, rows, cols):
    # Index a square from 1 to n. Outer ring is fixed plus.
    points = list(product(range(n+2), repeat=2))
    inner = [v for v in points if 0 not in v and n+1 not in v]
    bit = {v: 1 << i for i,v in enumerate(inner)}
    adj = {v: [w for w in points if sum(abs(x-y) for x,y in zip(v,w)) == 1]
           for v in points}
    edges = [(v,w) for v in points for w in adj[v] if v < w and (v in bit or w in bit)]
    def grid(v):
        x,y = v
        return x in cols or y in rows
    def cross(v,w):
        return (v[0] == w[0] and v[0] in cols) or (v[1] == w[1] and v[1] in rows)
    bonds = {e for e in edges if cross(*e)}
    sites = {v for v in inner if grid(v)}
    faces = []
    for x,y in product(range(n+1),repeat=2):
        corners = ((x,y),(x+1,y),(x+1,y+1),(x,y+1))
        around = tuple(tuple(sorted((corners[i],corners[(i+1)%4]))) for i in range(4))
        faces.append((corners,around))
    def pin(mask):
        def minus(v):
            return bool(mask & bit.get(v,0))
        walls = {e for e in edges if minus(e[0]) != minus(e[1])}
        links = defaultdict(list)
        extra = {}
        for corners,around in faces:
            hit = [e for e in around if e in walls]
            if not hit:
                continue
            assert len(hit) in (2,4)
            if len(hit) == 4:
                pairs = [(around[i-1],around[i]) for i in range(4) if minus(corners[i])]
            else:
                pairs = [tuple(hit)]
            for a,b in pairs:
                links[a].append(b)
                links[b].append(a)
                common = set(a).intersection(b)
                if common and not minus(next(iter(common))):
                    extra[frozenset((a,b))] = next(iter(set(corners)-set(a)-set(b)))
        seen = set(walls & bonds)
        todo = list(seen)
        pinned = set(sites)
        forced = set()
        pairs = set()
        while todo:
            a = todo.pop()
            pinned.update(a)
            assert len(links[a]) == 2
            for b in links[a]:
                k = frozenset((a,b))
                pairs.add(k)
                if k in extra:
                    forced.add(extra[k])
                if b not in seen:
                    seen.add(b)
                    todo.append(b)
        def word(S):
            return sum(bit.get(v,0) for v in S)
        # Recover signs solely from retained edges along horizontal paths.
        even = {v: sum(( (x,v[1]), (x+1,v[1]) ) in seen for x in range(v[0])) % 2
                for v in inner}
        bare = word(pinned)
        pinned.update(forced)
        pm = word(pinned)
        assert all(minus(v) == even[v] for v in pinned if v in bit)
        remaining = set(inner)-pinned
        while remaining:
            stack = [remaining.pop()]
            signs = set()
            while stack:
                for q in adj[stack.pop()]:
                    if q in remaining:
                        remaining.remove(q)
                        stack.append(q)
                    elif q in pinned or q not in bit:
                        signs.add(minus(q))
            assert len(signs) == 1
        return frozenset(pairs), (pm,pm & mask), (bare,bare & mask), len(edges)-2*len(walls)
    fibers = {}
    barecodes = {}
    counts = defaultdict(int)
    hist = defaultdict(lambda: defaultdict(int))
    bad = 0
    for m in range(1 << (n*n)):
        key,code,bare,h = pin(m)
        assert fibers.setdefault(key, code) == code
        counts[key] += 1
        hist[key][h] += 1
        assert barecodes.setdefault(key,bare) == bare
    for key,(pm,value) in fibers.items():
        # Common pins and exact cardinality prove equality with the cylinder.
        assert counts[key] == 1 << (n*n-pm.bit_count())
        bad += int(counts[key] < 1 << (n*n-barecodes[key][0].bit_count()))
    beta = log(1+sqrt(2))/2
    # Independently compute the triangular second difference by reweighting.
    def law(t):
        z = {g:sum(c*exp((beta+t/n)*h) for h,c in H.items()) for g,H in hist.items()}
        norm = sum(z.values())
        return {g:val/norm for g,val in z.items()}
    allH = defaultdict(int)
    for counts0 in hist.values():
        for e,c in counts0.items():
            allH[e] += c
    def variance(H,b):
        weights = [(v, c*exp(b*v)) for v,c in H.items()]
        z = sum(w for _,w in weights)
        avg = sum(w*v for v,w in weights)/z
        return sum(w*(v-avg)**2 for v,w in weights)/z
    # Compute the density curvature separately from variances of the full
    # and pinned Hamiltonians. The kernel is triangular in inverse temperature.
    def difference(H,s):
        def fun(u):
            b = beta + s*u
            return (1-abs(1-u))*(variance(allH,b)-variance(H,b))
        k = 80
        return s**2*sum((4 if i%2 else 2)*fun(i/k) for i in range(1,2*k))/(3*k)
    p0 = law(0)
    probes = sorted(fibers,key=lambda g:counts[g])
    probes = [probes[i] for i in (0,len(probes)//2,-1)]
    for t in (-.12,.12):
        p1,p2 = law(t),law(2*t)
        left = sum(p1[g]**2/p0[g] for g in fibers)
        assert left >= 1-1e-11
        gaps = []
        for g in probes:
            rhs = difference(hist[g],t/n)
            lhs = 2*log(p1[g])-log(p2[g])-log(p0[g])
            assert abs(lhs-rhs) < 1e-9
            gaps.append(abs(lhs+rhs))
        assert max(gaps)>1e-5  # reversing the curvature sign fails
    print('grid',n,sorted(rows),sorted(cols),'configurations',1 << (n*n),
          'records',len(fibers),'failures without extra pins',bad)
    return bad

def fk_test():
    # On all bond configurations of a 3 x 3 graph compare direct sums over
    # spin states, parity of clusters and crossed-pair correction.
    vertices = list(product(range(3),repeat=2))
    edges = [(i,j) for i,j in combinations(range(9),2)
             if sum(abs(x-y) for x,y in zip(vertices[i],vertices[j])) == 1]
    pairs = [((0,2),(6,8)), ((0,1),(6,7)), ((0,4),(8,3))]
    for beta in (.35, .5):
        p = 1-exp(-2*beta)
        numer = [[0.0,0.0,0.0] for _ in pairs]
        spin = [0.0]*len(pairs)
        Z = Q = 0
        for signs in product((-1,1),repeat=9):
            weight = exp(beta*sum(signs[i]*signs[j] for i,j in edges))
            Q += weight
            for k,((x,y),(v,w)) in enumerate(pairs):
                spin[k] += weight*signs[x]*signs[y]*signs[v]*signs[w]
        for mask in range(1 << len(edges)):
            labels = list(range(9))
            for i,(v,w) in enumerate(edges):
                if (mask >> i) & 1:
                    labels = [labels[v] if z == labels[w] else z for z in labels]
            n = mask.bit_count()
            weight = p**n*(1-p)**(len(edges)-n)*2**len(set(labels))
            Z += weight
            for k,((x,y),(v,w)) in enumerate(pairs):
                a,b,c,d = (labels[i] for i in (x,y,v,w))
                joined = a == b and c == d
                crossed = a != b and ((a == c and b == d) or (a == d and b == c))
                even = all([a,b,c,d].count(z)%2 == 0 for z in (a,b,c,d))
                assert int(even) == int(joined)+int(crossed)
                for j,r in enumerate((joined,crossed,even)):
                    numer[k][j] += weight*r
        for k,(same,cross,both) in enumerate(numer):
            assert isclose(both/Z,spin[k]/Q,rel_tol=1e-10)
            assert cross/Z > 1e-6
        print('FK beta',beta,'states',1 << len(edges),'pairings',len(pairs),
              'smallest crossed contribution',round(min(v[1] for v in numer)/Z,7))

if __name__ == '__main__':
    bad = sum(square(*args) for args in [(3,{2},set()), (3,{1},{2}), (4,{2},{3})])
    assert bad > 0
    fk_test()
    print('Finite checks passed. These do not test a continuum limit.')
