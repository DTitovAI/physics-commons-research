"""Check all pairs of selected edges sharing an elementary plaquette.
Run in the infinite covering grid. For L>=5 the support in each coordinate
has diameter at most three, so distinct selected vertices do not acquire a new
unit step or identification on passing to the torus."""
from itertools import combinations
from collections import Counter
def shift(u,d):
    return tuple(a+((i+1==abs(d))*(1 if d>0 else -1)) for i,a in enumerate(u))
def edge(x,d):return frozenset([x,shift(x,d)])
def squares(e):
    x,y=sorted(e)
    return {e|frozenset([shift(x,d),shift(y,d)]) for d in [-4,-3,-2,-1,1,2,3,4] if shift(x,d)!=y and shift(y,d)!=x}
def catalog():
    x=(0,)*4
    for i,d in enumerate((1,2,-1,-2)):
        yield ('P',i,0),edge(x,d)
        s=(d-1 if d>1 else -2) if d>0 else (d+1 if d<-1 else 2)
        u=x
        for j,b in enumerate((s,d,-s)):
            yield ('D',i,j),edge(u,b)
            u=shift(u,b)
        assert u==shift(x,d)
        for a in [3,-3,4,-4]:yield ('F',i,a),edge(shift(x,a),d)
        x=shift(x,d)
if __name__=='__main__':
    edges=dict(catalog());assert len(edges)==len(set(edges.values()))==32
    counts=Counter()
    for e,f in combinations(edges,2):
        p=squares(edges[e])&squares(edges[f])
        assert len(p)<=1
        if not p:continue
        if e[0]==f[0]=='P':counts['PP']+=1
        elif e[0]==f[0]=='D':
            if e[1]==f[1]:counts['DDsame']+=1
            else:
                assert (e[1]-f[1])%4 in (1,3)
                counts['DDcorner']+=1
        elif e[0]==f[0]=='F':
            assert e[2]==f[2]
            counts['FF']+=1
        else:
            assert e[0]=='P' and e[1]==f[1],(e,f)
            counts['P'+f[0]]+=1
    print(counts)
    assert counts==dict(PP=6,PD=12,PF=16,DDsame=12,DDcorner=4,FF=24)

