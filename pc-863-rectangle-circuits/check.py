"""Exact Bell enumeration. Run with Python >= 3.9, assertions enabled."""
import itertools as it
from collections import Counter
from math import gcd, factorial
from functools import lru_cache
import sys
import json
from pathlib import Path
from math import comb

assert __debug__


def primitive(row):
    d = gcd(*row)
    return tuple(x//d for x in row) if d else tuple(row)


def reduce_rows(columns):
    """Return rank and one primitive dependence, if any."""
    n = len(columns)
    basis = {}
    relation = ()
    for i, col in enumerate(columns):
        row = tuple(col) + tuple(int(j == i) for j in range(n))
        for j in range(len(col)):
            if not row[j]:
                continue
            if j not in basis:
                basis[j] = row
                break
            other = basis[j]
            row = primitive([other[j]*a-row[j]*b for a,b in zip(row,other)])
        else:
            relation = row[-n:]
    return len(basis), relation


def bit(a,i):
    return (a >> i) & 1


def subsets_reps(group, size):
    """All orbits of nonempty supports of size <= size, without repetition."""
    pool = {()}
    for r in range(1, size+1):
        seen = set()
        nxt = set()
        for s in sorted(pool):
            for i in range(len(group[0])):
                if i in s:
                    continue
                key = tuple(sorted(s+(i,)))
                if key in seen:
                    continue
                orbit = {tuple(sorted(g[j] for j in key)) for g in group}
                seen.update(orbit)
                nxt.add(min(orbit))
                yield min(orbit)
        assert len(seen)==comb(len(group[0]),r)
        pool = nxt


def catalogue(p,q,emit=False):
    # These two sample runs have p,q>=3, so different cells have different lines.
    assert 3 <= p <= q
    h = (p-1)*(q-1)
    size = p+q
    full = (1<<size)-1
    rb, cb = (1<<p)-1, ((1<<q)-1)<<p
    cells = [(1<<i)|(1<<(p+j)) for i in range(p) for j in range(q)]
    lines = [(a,b) for a in range(2,1<<p,2) for b in range(2,1<<q,2)]
    ids = {ab:i for i,ab in enumerate(lines)}
    cols = [tuple(bit(a,i)*bit(b,j) for i in range(1,p) for j in range(1,q))
            for a,b in lines]
    def direction(mask):
        a,b = mask & rb, mask >> p
        # Direction of the product of two indicators in mixed differences.
        if a in (0,rb) or b in (0,cb>>p):
            return None,0
        sign = 1
        if a & 1:
            a ^= rb
            sign *= -1
        if b & 1:
            b ^= cb>>p
            sign *= -1
        return ids[a,b], sign

    cut = {}
    for i,(a,b) in enumerate(lines):
        cut[i,-1] = a | (b<<p)
        cut[i,1] = a | (cb^(b<<p))
    cell = {direction(c):c for c in cells}
    assert len(cell) == p*q
    perms = []
    for u,v in it.product(it.permutations(range(p)),it.permutations(range(p,size))):
        perms.append(u+v)
        if p == q:
            perms.append(v+u)
    maps = [tuple(sum(bit(t,i)<<g[i] for i in range(size))
                  for t in range(full+1)) for g in perms]
    action = [[direction(g[a|(b<<p)]) for a,b in lines] for g in maps]
    group = [tuple(i for i,s in g) for g in action]

    def signed_circuits():
        for support in subsets_reps(group,h+1):
            if len(support)==1:
                j = support[0]
                yield ((j,-1),(j,1))
                continue
            rank, rel = reduce_rows([cols[j] for j in support])
            if rank!=len(support)-1 or not all(rel):
                continue
            # Both orientations unless interchanged by the support stabilizer.
            neg = tuple(zip(support,(-x for x in rel)))
            pos = tuple(zip(support,rel))
            yield pos
            if not any(tuple(sorted((g[j][0],g[j][1]*x) for j,x in pos))==neg
                       for g in action):
                yield neg

    @lru_cache(None)
    def chains(cuts):
        # Nonempty nested lists, oriented up to reversal plus complement.
        if not cuts:
            return ()
        options = [(m,full^m) for m in cuts]
        out = []
        for orient in it.product(*options):
            if orient[0]!=cuts[0]:
                continue
            line = tuple(sorted(orient))
            if all(a!=b and a&b==a for a,b in zip(line,line[1:])):
                out.append(line)
        return tuple(out)

    @lru_cache(None)
    def groupings(cuts):
        if not cuts:
            return ((),)
        out = []
        head,*tail = cuts
        for r in range(len(tail)+1):
            for rest in it.combinations(tail,r):
                for seq in chains((head,)+rest):
                    left = tuple(t for t in tail if t not in rest)
                    for g in groupings(left):
                        out.append((seq,)+g)
        return tuple(out)

    @lru_cache(None)
    def extra(seq,miss):
        # Break each level into connected components using available equality cells.
        last = 0
        more = []
        for end in seq+(full,):
            remaining = end ^ last
            while remaining:
                block = remaining & -remaining
                old = 0
                while old!=block:
                    old = block
                    for c in cells:
                        if c & block and c & remaining == c and c not in miss:
                            block |= c
                last |= block
                remaining ^= block
                if remaining:
                    j,s = direction(last)
                    more.append(cols[j] if s else (0,)*h)
        return tuple(more)

    def key(z,groups,perm):
        # Cuts are unordered within a chain once their nested orientation is known.
        return (tuple(sorted(perm[t] for t in z)),
                tuple(sorted(tuple(sorted(min(perm[m],full^perm[m]) for m in seq))
                             for seq in groups)))

    nc = 0
    rejected = 0
    count = Counter()
    labelled = Counter()
    inactive = Counter()
    samples = []
    for circuit in signed_circuits():
        nc += 1
        base = [cols[i] for i,x in circuit]
        directions = tuple((i,1 if x>0 else -1) for i,x in circuit)
        weights = {cut[d]:abs(x) for d,(i,x) in zip(directions,circuit)}
        stab = [g for g,a in zip(maps,action) if
                tuple(sorted((a[j][0],a[j][1]*x) for j,x in circuit))==circuit]
        assert stab
        maybe = [d for d in directions if d in cell]
        seen = set()
        for mask in range(1<<len(maybe)):
            selected = {d for i,d in enumerate(maybe) if bit(mask,i)}
            miss = tuple(sorted(cell[d] for d in selected))
            cuts = tuple(sorted(cut[d] for d in directions if d not in selected))
            if len(cuts)<2:
                continue
            for rows in groupings(cuts):
                r = len(rows)
                if r<2:
                    continue
                add = tuple(c for row in rows for c in extra(row,miss))
                if len(circuit)+len(add)>h+1 or (add and
                        reduce_rows(base+list(add))[0]!=len(circuit)+len(add)-1):
                    rejected += 1
                    continue
                k = key(miss,rows,maps[0])
                if k in seen:
                    continue
                orbit = {key(miss,rows,g) for g in stab}
                seen.update(orbit)
                count[r] += 1
                inactive[len(miss)] += 1
                labelled[r] += len(maps)*len(orbit)//len(stab)*factorial(r)*(2**r)
                # Emit one representative per class as integer slacks and potentials.
                z = [2*weights[cut[direction(c)]] if c in miss else 0 for c in cells]
                w = [tuple(sum(bit(m,i)*weights[m if not m&1 else full^m]
                               for m in row) for i in range(size)) for row in rows]
                samples.append((z,w))
                if emit:
                    print(z,w)
        groupings.cache_clear()
        chains.cache_clear()
        extra.cache_clear()
    print('rank-filter rejections before deduplication',rejected)
    print('arities',p,q,'circuits',nc,'classes',sorted(count.items()),
          'with missing cells',sorted(inactive.items()),'labelled on active inputs',
          sorted(labelled.items()),flush=True)
    return samples,count,labelled,perms

def mixed(table,p,q):
    return [table[q*i+j]-table[q*i]-table[j]+table[0]
            for i in range(1,p) for j in range(1,q)]


def check_table(p,q,z,w):
    """Certify a facet in original observable coordinates, independently of cuts."""
    n = len(w)
    dim = (n+1)*(p+q-1)
    coeff = [tuple(v[i]-v[p+j] for i in range(p) for j in range(q)) for v in w]
    base = [z[t]+sum(abs(f[t]) for f in coeff) for t in range(p*q)]
    assert min(z)==0 and max(base)>0
    assert not any(mixed(base,p,q))
    assert all(not any(mixed(f,p,q)) for f in coeff)
    assert all(any(f) for f in coeff)
    pivots = {}
    mod = 101
    for t in range(p*q):
        i,j = divmod(t,q)
        b = [1]+[int(k==i) for k in range(1,p)]+[int(k==j) for k in range(1,q)]
        for xs in it.product((-1,1),repeat=n):
            value = base[t]+sum(x*f[t] for x,f in zip(xs,coeff))
            assert value>=0
            if value or len(pivots)==dim-1:
                continue
            data = [x*y%mod for x in (1,)+xs for y in b]
            for k in range(dim):
                if not data[k]:
                    continue
                if k not in pivots:
                    inv = pow(data[k],-1,mod)
                    pivots[k] = [x*inv%mod for x in data]
                    break
                v = data[k]
                data = [(a-v*y)%mod for a,y in zip(data,pivots[k])]
    # A nonzero determinant modulo 101 is a nonzero integer.
    assert len(pivots)==dim-1


def double_check(p,q,print_rows):
    samples,count,labelled,perms = catalogue(p,q,print_rows)
    orbits = set()
    tally = Counter()
    def orient(v):
        return min(tuple(x-v[0] for x in v),tuple(v[0]-x for x in v))
    for z,w in samples:
        check_table(p,q,z,w)
        # Independent symmetry test on the reconstructed potentials.
        images = set()
        for g in perms:
            def index(a,b):
                return min(a,b)*q+max(a,b)-p
            slack = tuple(z[index(i,j)] for i in g[:p] for j in g[p:])
            rows = tuple(sorted(orient([v[i] for i in g]) for v in w))
            assert len(set(rows))==len(rows)
            images.add((slack,rows))
        key = min(images)
        assert key not in orbits
        orbits.add(key)
        r = len(w)
        tally[r] += len(images)*factorial(r)*2**r
    assert tally==labelled
    m = (p-1)*(q-1)+1
    classes = len(samples)+(1 if p==q else 2)
    total = 2*m*(p+q)+sum(comb(m,r)*v for r,v in tally.items())
    print('verified all representatives, m =',m,'including positivity',
          classes,'classes',total,'facets')
    atlas = Path(__file__).with_name('atlas.json')
    if q == 4:
        data = dict(p=p,q=q,format='Each entry is [cell slacks, node potential rows]. Row-major order. Single-event positive inequalities are separate.',entries=samples)
        if '--write-atlas' in sys.argv:
            atlas.write_text(json.dumps(data,separators=(',',':'))+'\n')
        if atlas.is_file():
            assert json.loads(atlas.read_text())==json.loads(json.dumps(data))
            print('atlas matches',len(samples),'non-positivity representatives')
    return classes,total


if __name__=='__main__':
    for q,expected in [(3,(10,166380)),(4,(342,8852111786))]:
        assert expected==double_check(3,q,'--list' in sys.argv)
