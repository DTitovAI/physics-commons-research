"""Exact row algebra, support order, and finite numerical curve diagnostics."""
from collections import defaultdict
from fractions import Fraction as F
from math import log2
from itertools import combinations

assert __debug__
data = {1: 'abcd', 2: 'ad', 3: 'abcd', 4: 'abcd'}
parties = [x+str(r) for r, xs in data.items() for x in xs] + ['-', '+']
labels = {p: (p[0] if len(p) == 2 else 'bc') for p in parties}
assert len(parties) == 16


def table(s):
    u = F(1, s)
    w = (s-1)*(s-2)*u
    v = 1-u
    return [(1, 'a', 'b', F(s+1, 2)-u+w), (1, 'b', 'a', u),
            (1, 'ab', 'cd', v), (2, 'd', 'a', v),
            (3, 'a', 'c', F(s-1, 2)), (3, 'ac', '', 1),
            (3, 'd', 'abc', s+w), (4, 'bd', '', v), (4, 'c', 'abd', v)]


def information(h, x, y, z=''):
    return h(x+z)+h(y+z)-h(z)-h(x+y+z)


def forms(h):
    def i(x, y, z=''):
        return information(h, x, y, z)
    return (i('a','b','c'), i('a','c','b'), i('b','c','a'),
            i('a','b')-i('a','b','d')-i('c','d'))


def signs():
    for k in range(1, 5):
        for letters in combinations('abcd', k):
            h = lambda x: int(set(x) == set(letters))
            P,Q,R,D = forms(h)
            for s in range(2, 101):
                t = s-1
                target = -t*D+F(t*(t+3),2)*P+F(t*(t+1),2)*Q+R+t*(t-1)*Q
                val = 0
                for r,x,y,l in table(s):
                    assert l >= 0 and set(x+y) <= set(data[r]) and not set(x)&set(y)
                    val += l*(h(x+y)-h(y))
                assert s*val-(2*s-1)*(s*h('abcd')-t*h('bc')) == target
    print('15 basis coordinates x 99 lengths: exact agreement')


def section():
    # Equality of label sets implies equality of the corresponding linear forms.
    def image(parts):
        return ''.join(sorted(set(''.join(labels[p] for p in parts))))
    counts = defaultdict(int)
    for k in range(1,17):
        for subset in combinations(parties,k):
            counts[image(subset)] += 1
    assert len(counts) == 15 and sum(counts.values()) == 65535
    assert image(parties[:-2]) == 'abcd'
    for sym, rows in [('-', '1'), ('+', '34')]:
        assert image([sym]) == image([sym]+[x+r for x in 'bc' for r in rows]) == 'bc'
    assert image(['-', '+']) == 'bc'
    for x in 'abcd':
        dx = [p for p in parties if p[0] == x]
        assert image(dx) == x and all(image([p]) == x for p in dx)
        if x in 'bc':
            assert image(dx[:1]) == image(dx[1:]) == image(dx)
    for r,x,y,_ in table(3):
        for letters in [x+y, y]:
            assert image([a+str(r) for a in letters]) == ''.join(sorted(letters))
    print('65535 coordinates: 15 images, port and row excesses vanish')


def suffixes(s):
    # Finest unit here is a party at a vertex. The atomic H and K operators
    # need never be split. Individual group projections are tracked separately.
    ops = []
    def put(name, support):
        assert support
        ops.append((name, set(support)))
    def group(i,r,t):
        return {(i,x+str(r)) for x in t}
    def dx(i,x):
        return {(i,p) for p in parties if p[0] == x}
    def edge(j,x):
        left = dx(j,x)-{(j,x+'1')} if j > 0 else set()
        right = {(j+1,x+'1')} if j < s else set()
        return left | right
    # Application order, earliest first.
    words = {1: ['abcd','cd','ab','b','a'], 2: ['ad','a'],
             3: ['abcd','abc','ac','c'], 4: ['abcd','abd','bd']}
    for i in range(1,s+1):
        put(('init',i), {(i,p) for p in parties[:-2]})
        for r,word in words.items():
            for t in word:
                put((r,i,t),group(i,r,t))
        for x in 'abcd':
            put(('K',i,x),dx(i,x))
    for j in range(s+1):
        for x in 'bc':
            put(('H',j,x),edge(j,x))
        if j not in (0,s):
            put(('F',j),{(j,'+'),(j+1,'-')})
    assert len(dict(ops)) == len(ops)
    assert all(not (a & b) for k,a in ops if k[0]=='F'
               for l,b in ops if l != k)
    def check(names, expected):
        touched = set()
        seen = set()
        for k,a in ops:
            if k in names:
                touched |= a
                seen.add(k)
            else:
                # This earlier-in-the-product factor must be movable to
                # before all chosen operations that have already been seen.
                assert not (a & touched), (s, names, k)
        assert touched == expected and seen == names
    n = 0
    for i in range(1,s+1):
        for r,x,y,_ in table(s):
            start = ''.join(sorted(x+y))
            word = words[r]
            sel = {(r,i,t) for t in word[word.index(start):]}
            expected = set()
            for a in x+y:
                sel.add(('K',i,a))
                expected |= dx(i,a)
                if a in 'bc':
                    for j in (i-1,i):
                        sel.add(('H',j,a))
                        expected |= edge(j,a)
            check(sel,expected)
            n += 1
        for x in 'bc':
            for a,b in [(i-1,i),(i,i-1)]:
                check({('K',i,x),('H',a,x),('H',b,x)},edge(a,x)|edge(b,x))
                n += 1
    return n


def curve():
    # Check first singular terms by exact changes in support.
    atoms = ['0000','0011','0101','1010']
    def project(a, coord):
        return ''.join(a['abcd'.index(x)] for x in coord)
    def new(coord):
        return int(project(atoms[0],coord) not in {project(a,coord) for a in atoms[1:]})
    assert forms(new) == (0,0,-1,1)
    for z in 'cd':
        for bit in '01':
            fiber = [a for a in atoms if project(a,z)==bit]
            assert min(len({project(a,x) for a in fiber}) for x in 'ab') == 1
    print('new-symbol coefficients in P,Q,R,D:', forms(new))
    print('k, Q/eps, D/eps, D/(P+Q), eps=2**(-k)')
    for k in [4,8,12,16,20,24]:
        eps = F(1,2**k)
        def h(coord):
            row = defaultdict(F)
            for a,w in zip(atoms,[eps]+[(1-eps)/3]*3):
                row[project(a,coord)] += w
            return -sum(float(p)*log2(p) for p in row.values())
        P,Q,R,D = forms(h)
        assert abs(P) < 1e-12 and Q>0 and D>0
        print(k, *(round(v,7) for v in [Q/eps,D/eps,D/(P+Q)]))


if __name__ == '__main__':
    signs()
    section()
    print('suffix checks, s=2 through 6:',sum(suffixes(s) for s in range(2,7)))
    curve()
    print('Finite checks only. The analytic and asymptotic arguments are in proof.md.')
