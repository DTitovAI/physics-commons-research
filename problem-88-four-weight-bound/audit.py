"""Check output maps without using the grower's orientation or mask algorithms."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
from functools import lru_cache
from hashlib import sha256
import sys

@lru_cache(maxsize=None)
def quads(k):
    return frozenset(frozenset(q) for q in combinations(range(k),4))

def connected(graph):
    pending=[next(iter(graph))]
    reached=set()
    while pending:
        x=pending.pop()
        if x not in reached:
            reached.add(x)
            pending.extend(graph[x])
    return len(graph)==len(reached)

def cycle(graph):
    assert len(graph)>=3 and all(len(nb)==2 for nb in graph.values())
    assert connected(graph)

def signable(G):
    # The triangles of a barycentric subdivision admit coherent orientations
    # iff triangle signs alternate across the three kinds of adjacencies.
    c={next(iter(G)):0}
    stack=list(c)
    while stack:
        x=stack.pop()
        for y in G[x]:
            if y not in c:
                c[y]=1-c[x]
                stack.append(y)
            if c[y]==c[x]:
                return False
    return True

def inspect(line):
    k,claim,n,*raw=map(int,line.split())
    assert 6<=k<=12 and 0<n<=78 and len(raw)==4*n
    P=frozenset(range(k))
    def members(t):
        assert 0<t<2**k-1
        return frozenset(i for i in P if t&(1<<i))
    edge=[tuple(members(v) for v in raw[i:i+4]) for i in range(0,len(raw),4)]
    F={f for e in edge for f in e[:2]}
    V={v for e in edge for v in e[2:]}
    assert n==len(F)+len(V) and len(F)<=26
    assert len({frozenset((x,P-x)) for x in F|V})==len(F)+len(V)
    faces=defaultdict(lambda:defaultdict(list))
    links=defaultdict(lambda:defaultdict(list))
    corners=defaultdict(list)
    flags=defaultdict(list)
    def join(a,b):
        flags[a].append(b)
        flags[b].append(a)
    for j,(f,g,u,v) in enumerate(edge):
        assert f!=g and u!=v and not u&v
        assert {u,v} in [{f&g,P-(f|g)},{f-g,g-f}]
        for h in [f,g]:
            faces[h][u].append(v)
            faces[h][v].append(u)
            join((h,j,u),(h,j,v))
            for w in [u,v]:
                corners[h,w].append(j)
        for w in [u,v]:
            links[w][f].append(g)
            links[w][g].append(f)
            join((f,j,w),(g,j,w))
    for (h,w),ids in corners.items():
        a,b=ids
        join((h,a,w),(h,b,w))
    assert len(flags)==4*n and all(len(L)==3 for L in flags.values()) and connected(flags)
    for a,b in combinations(F,2):
        assert a&b and a-b and b-a and P-(a|b)
    for v in V:
        assert len(v)>=2
        cycle(links[v])
    for f in F:
        cycle(faces[f])
        assert len(faces[f])>=4 and len(faces[f])%2==0
        for u in V:
            assert not f<=u and not P-f<=u
            assert (u<f or u<P-f)==((f,u) in corners)
        for A in (f,P-f):
            C=[u for u in V if u<A]
            assert 2*len(C)==len(faces[f])
            assert all(u|v==A for u,v in combinations(C,2))
    orientation=signable(flags)
    assert int(orientation)==claim
    live={q for q in quads(k) if all(q&v for v in V)}
    exchange={q for q in live if all(any((q-{i})|{x} in live for i in q) for x in P-q)}
    def covers(candidates):
        return all(any(q&v=={i} for q in candidates) for v in V for i in v)
    return k,orientation,covers(live),covers(exchange),min(map(len,faces.values()))

def report(lines):
    if not __debug__:
        raise RuntimeError('Run without -O')
    test=Path(__file__).with_name('klein-control.txt').read_text().strip()
    k,orient,hit,exchange,_=inspect(test)
    assert k==8 and not orient and hit and not exchange
    print('Control: nonorientable, passes quartet hits, fails replacement.')
    damaged=False
    try:
        inspect(test.replace('8 0 ','8 1 ',1))
    except AssertionError:
        damaged=True
    assert damaged
    print('Control with reversed orientation claim: rejected.')
    tally=Counter()
    for L in sorted(lines):
        k,orient,hit,exchange,smallest=inspect(L)
        assert hit and exchange
        tally[k,smallest,orient]+=1
    digest=sha256((''.join(v+'\n' for v in sorted(lines))).encode()).hexdigest()
    print('Geometry and quartet checks:',len(lines),'records')
    print('Sorted edge record digest:',digest)
    print('Orientable by K:',[sum(v for (j,s,b),v in tally.items() if j==k and b) for k in range(6,13)])
    print('Nonorientable:',sum(v for (j,s,b),v in tally.items() if not b))
    assert not any(not b for j,s,b in tally)
    return digest

if __name__=='__main__':
    report(Path(sys.argv[1]).read_text().splitlines())
