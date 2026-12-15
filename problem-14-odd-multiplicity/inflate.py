"""Finite checks for the inflation theorem. Needs only Python 3.10+."""
from collections import Counter
from pathlib import Path
import json
from stars import labels, check_map
root = Path(__file__).resolve().parent


def norm(s):
    assert 0 < s < 255
    return min(s, 255-s)   # terminal O has bit 7


def instructions():
    return json.loads((root/'boxes.json').read_text())


def verify_box(z):
    x,y,l,r,d,f = (z[j] for j in ('X','Y','core_left','core_right','d','table'))
    a,b = x & ~y, y & ~x
    assert (x & y).bit_count() == 1 and (a | b) >> d & 1
    assert a and b and x | y < 255
    m = len(l)
    L, R = l+[x,y], r+[b,a]
    assert len(r) == m+1
    assert set(map(norm,L)).isdisjoint(map(norm,R))
    u,v = labels(7,L), labels(7,R)
    assert len(set(u)) == 8
    assert all((i^j).bit_count() == (k^h).bit_count()
               for i,k in zip(u,v) for j,h in zip(u,v))
    w = 1 << m
    assert len(f) == 5*w and all(0 <= t < 8*w for t in f)
    edges = 0
    for i in range(5*w):
        for j in range(m+2 if i < 4*w else m):
            if not (i >> j) & 1:
                assert (f[i]^f[i | 1<<j]).bit_count() <= 1
                edges += 1
        if i//w in (1,2):
            assert (f[i]^f[4*w+i%w]).bit_count() <= 1
            edges += 1
    for i in range(8):
        q = [4,2,1,0][u[i]//w]
        assert f[q*w+u[i]%w] == v[i]
    assert f[3*w+u[d]%w] == 6*w+v[d]%(2*w)
    return edges


def instance(z,s):
    """Produce oriented region masks. The last point of the seed is at bit 7."""
    assert s >= 1
    x,y,l,r,d = (z[j] for j in ('X','Y','core_left','core_right','d'))
    v = (x & y).bit_length()-1
    aa,bb = x & ~y, y & ~x
    rows = []
    # Original eight rows, replacing v by V_1. Additional V_j and D_i follow.
    for p in range(8):
        if p == v:
            word = '11'+'01'*(s-1)
        elif aa >> p & 1:
            word = '10'*s
        elif bb >> p & 1:
            word = '01'*s
        else:
            word = '00'*s
        rows.append((p,word))
    for j in range(2,s+1):
        rows.append((v,'10'*(j-1)+'11'+'01'*(s-j)))
    for j in range(1,s):
        rows.append((d,'01'*j+'10'*(s-j)))
    def side(core, right):
        columns = [sum(((g >> p) & 1)<<j for j,(p,_) in enumerate(rows)) for g in core]
        for k in range(2*s):
            columns.append(sum((int(h[k]) ^ int(right and '1' in h)) << j
                               for j,(_,h) in enumerate(rows)))
        return columns
    return side(l,False),side(r,True)


def transform(z,s,bits):
    m = len(z['core_left'])
    h = bits >> m
    x = bits % (1 << m)
    word = format(h,'0%db'%(2*s))[::-1]
    if not h:
        q = 4
    else:
        q = (word.index('1') % 2) + 2*(word[::-1].index('1') % 2)
    t = z['table'][x + (q << m)]
    answer = t % (1 << (m+1))
    answer |= (t >> (m+1) & 1) << (m+1)
    answer |= (t >> (m+2)) << (m+2*s)
    previous = None
    for i,bit in enumerate(word):
        if bit == '0':
            continue
        if previous is not None and (i-previous) % 2 == 0:
            answer |= 1 << (m+1+previous+1)
        previous = i
    return answer


def profile(z,t):
    """Signed sizes of smaller shores with multiplicities, as functions of t=s-1."""
    x,y,l,r,d = (z[j] for j in ('X','Y','core_left','core_right','d'))
    active = (x & y) | (1 << d)
    h = []
    for core,special in [(l,[x,y]),(r,[y & ~x,x & ~y])]:
        def small(b):
            return min(b,8+2*t-b)
        sizes = [small(g.bit_count()+t*(g & active).bit_count()) for g in core]
        sizes += (t+1)*[small(g.bit_count()+t) for g in special]
        h.append(tuple(sorted(sizes)))
    return tuple(h)


def check():
    assert __debug__
    items = instructions()
    assert len(items) == 27
    edges = sum(verify_box(z) for z in items)
    print('boxes',len(items),'edges',edges)
    seeds = json.loads((root/'submission/facets.json').read_text())['facets']
    for z in items:
        old = seeds[z['seed']-1]
        for side,original in zip(instance(z,1),['lhs','rhs']):
            masks = [sum(1 << 'ABCDEFG'.index(c) for c in region)
                     for region,w in old[original] for _ in range(w)]
            assert Counter(map(norm,side)) == Counter(masks)
    for t in range(12):
        n = 7+2*t
        profiles = set()
        for z in items:
            l,r = instance(z,t+1)
            m = (1 << (n+1))-1
            assert set(l).isdisjoint(r) and not set(l).intersection(m-g for g in r)
            u,v = labels(n,l),labels(n,r)
            assert len(set(u)) == n+1
            assert all((i^j).bit_count()==(k^h).bit_count()
                       for i,k in zip(u,v) for j,h in zip(u,v))
            signature = tuple(tuple(sorted(min(a.bit_count(),n+1-a.bit_count())
                                           for a in g)) for g in (l,r))
            assert profile(z,t) == signature
            profiles.add(signature)
            if t <= 2:
                table = [transform(z,t+1,x) for x in range(1<<len(l))]
                check_map(n,l,r,table)
        print(n,'size profiles',len(profiles))
        assert len(profiles) >= [4,20,24,26][min(3,t)]
    print('finite box conditions and tail profile test passed')


if __name__ == '__main__':
    check()
