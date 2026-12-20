"""Local check in the cover and on two small tori. Independent of the group integrals."""
from collections import Counter
from itertools import combinations

def check(L):
    def add(x,d):
        y=list(x)
        y[abs(d)-1]+=1 if d>0 else -1
        return tuple(j%L if L else j for j in y)
    def edge(x,y):return frozenset((x,y))
    dirs=(-4,-3,-2,-1,1,2,3,4)
    def faces(e):
        x,y=tuple(e)
        out=set()
        for d in dirs:
            u,v=add(x,d),add(y,d)
            if u==y or v==x:continue
            out.add(frozenset([e,edge(x,u),edge(y,v),edge(u,v)]))
        assert len(out)==6
        return out
    x=(0,0,0,0)
    P=set()
    types={}
    frames={}
    adjacent={}
    def register(e,t,path):
        assert e not in types
        types[e]=t
        frames[e]=set(path)
    for d,o in [(1,-2),(2,1),(-1,2),(-2,-1)]:
        y=add(x,d)
        e=edge(x,y)
        register(e,'P',P)
        for z in (o,-3,3,-4,4):
            u,v=add(x,z),add(y,z)
            h,j,k=edge(x,u),edge(u,v),edge(v,y)
            if z==o:
                register(h,'D',P)
                register(j,'D',P|{h})
                register(k,'D',P|{h,j})
            else:register(j,'F',P|{h})
            adjacent[frozenset((e,h,j,k))]='D' if z==o else 'F'
        P.add(e)
        x=y
    assert len(types)==32 and len(adjacent)==20
    assert set.union(*(faces(e) for e in P))==set(adjacent)|{frozenset(P)}
    touched=Counter()
    for q,kind in adjacent.items():
        assert Counter(types[e] for e in q if e in types)==Counter({'P':1,kind:3 if kind=='D' else 1})
        neighbours=[s for e in q-P for s in faces(e) if s!=q]
        assert len(neighbours)==len(set(neighbours))==15
        common=[len(s&P) for s in neighbours]
        assert max(common)<=1 and sum(common)<=2
        touched[sum(common)]+=1
    diag=Counter()
    cross=Counter()
    for q in set.union(*(faces(e) for e in types)):
        if q==P or q in adjacent:continue
        hits=[e for e in q if e in types]
        assert not q&P
        for e in hits:
            assert not frames[e]&q
            diag[types[e]]+=1
        for e,f in combinations(hits,2):
            assert types[e]==types[f]
            cross[types[e]]+=1
    assert diag==dict(D=60,F=80) and cross==dict(D=4,F=24)
    print("side",L or "cover","contacts",dict(sorted(touched.items())),"diagonal",dict(sorted(diag.items())),"unordered mixed",dict(sorted(cross.items())))
if __name__=='__main__':
    for side in (0,5,6,7):check(side)
