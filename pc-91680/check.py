"""Finite diagnostics only. Python 3.9 or later, standard library, assertions on."""
from collections import defaultdict, Counter
from itertools import product
from functools import lru_cache

def edge(a,b):
    return tuple(sorted((a,b)))

def cycle(vertices):
    return {edge(u,v) for u,v in zip(vertices,vertices[1:]+vertices[:1])}

def patterns(d):
    outer=[(0,0),(1,0),(2,0),(3,0),(3,1),(3,2),
           (3,3),(2,3),(1,3),(0,3),(0,2),(0,1)]
    cover=outer[:5]+[(2,1),(1,1),(1,2),(2,2)]+outer[5:]
    if d==2:
        graph=cycle(outer)
    else:
        graph=set()
        for z in range(4):
            graph.update(cycle([(x,y,z) for x,y in (outer if z in (1,2) else cover)]))
        for z,y in [(0,0),(2,0),(1,3)]:
            for k in [z,z+1]:
                graph.remove(edge((0,y,k),(1,y,k)))
            for x in (0,1):
                graph.add(edge((x,y,z),(x,y,z+1)))
    def v(x,y):
        return (x,y)+(1,)*(d-2)
    begin,end=v(3,1),v(3,2)
    graph.remove(edge(begin,end))
    paths=[]
    for extra in (0,1):
        if extra:
            graph.remove(edge(v(0,1),v(0,2)))
            via=[v(0,1),v(1,1),v(1,2),v(0,2)]
            graph.update(edge(u,w) for u,w in zip(via,via[1:]))
        left=graph.copy()
        path=[begin]
        while left:
            matches=[e for e in left if path[-1] in e]
            assert len(matches)==1
            a,b=matches[0]
            left.remove((a,b))
            assert sum(abs(x-y) for x,y in zip(a,b))==1
            path.append(a if path[-1]==b else b)
        assert path[-1]==end and len(set(path))==len(path)
        cube=set(product(range(4),repeat=d))
        surface={u for u in cube if 0 in u or 3 in u}
        assert surface<=set(path)<=cube
        assert len(path)==len(surface)+2*extra
        paths.append(path)
    print('d',d,'pattern lengths',*[len(p)-1 for p in paths])
    return paths

@lru_cache(None)
def walks(n):
    ans=defaultdict(list)
    def rec(path,used):
        x,y=path[-1]
        if len(path)==n+1:
            mask=sum(1<<((u+10)*21+v+10) for u,v in path[1:-1])
            ans[x,y].append((mask,tuple(edge(a,b) for a,b in zip(path,path[1:]))))
            return
        for w in ((x+1,y),(x-1,y),(x,y-1),(x,y+1)):
            if w not in used:
                rec(path+[w],used|{w})
    assert n<=9
    rec([(0,0)],{(0,0)})
    return ans

def counts(lengths):
    A,B,C=map(walks,lengths)
    shapes=Counter()
    for t in set(A)&set(B)&set(C):
        for ma,ea in A[t]:
            for mb,eb in B[t]:
                if ma&mb:
                    continue
                for mc,ec in C[t]:
                    if (ma|mb)&mc:
                        continue
                    edges=ea+eb+ec
                    assert len(set(edges))==sum(lengths)
                    x=min(u for e in edges for u,v in e)
                    y=min(v for e in edges for u,v in e)
                    shape=tuple(sorted((u-x,v-y,w-x,z-y) for (u,v),(w,z) in edges))
                    shapes[shape]+=1
    # Independent cross-check by direct enumeration of disjoint vertex lists.
    expected={(3,5,5):24,(3,3,7):32,(3,3,5):0,(1,5,5):56,
              (4,6,6):88,(4,4,8):128,(4,4,6):0,(2,6,6):280,
              (5,7,7):488,(5,5,9):832,(5,5,7):16,(3,7,7):1664}
    assert sum(shapes.values())==expected[lengths]
    assert all(m==4 for m in shapes.values())
    print(lengths,'ordered',sum(shapes.values()),'translation classes',len(shapes))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    for d in (2,3):
        patterns(d)
    for h in (3,4,5):
        for L in [(h,h+2,h+2),(h,h,h+4),(h,h,h+2),(h-2,h+2,h+2)]:
            counts(L)
