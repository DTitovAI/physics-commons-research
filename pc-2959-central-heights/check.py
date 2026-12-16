"""Finite diagnostics for cuts.md. Standard library only."""
from itertools import product
from collections import Counter

steps=((1,0),(-1,0),(0,1),(0,-1))
def add(x,e):
    return (x[0]+e[0],x[1]+e[1])
def nbs(x):
    return {add(x,e) for e in steps}
def hood(S):
    return set().union(*(nbs(x) for x in S))
def components(S):
    left=set(S)
    while left:
        part={left.pop()}
        while True:
            t=hood(part)&left
            if not t: break
            part.update(t)
            left-=t
        yield part
def check(A):
    B=hood(A)
    P=hood(B)-A
    sites=A|B|P
    order=sorted(sites)
    def holes(f,mask):
        reach=set(P)
        while True:
            more={y for y in hood(reach)&B if y not in mask and f[y]<0}
            new=reach|(hood(more)&A)
            if new==reach:
                return [D for D in components(sites-reach-more) if D&A]
            reach=new
    c=Counter()
    for aval in product((-2,0,2),repeat=len(A)):
        h=dict.fromkeys(P,0)
        h.update(zip(sorted(A),aval))
        opts=[[t for t in (-1,1,3) if all(abs(h[a]-t)==1 for a in nbs(b))]
              for b in sorted(B)]
        for bval in product(*opts):
            h.update(zip(sorted(B),bval))
            c['fillings']+=1
            parts=holes(h,set())
            if not parts: continue
            c['with_holes']+=1
            if len(parts)>1: c['several']+=1
            if 3 in bval: c['deep']+=1
            for e in steps:
                for sparse in [False,True]:
                    mask=set()
                    slots=[]
                    g=h.copy()
                    for D in parts:
                        for v in D:
                            g[v]=1-h[add(v,e)]
                            if nbs(v)<=D: continue
                            assert h[v]==1 and all(h[t]==0 for t in nbs(v)-D)
                            exposure=sparse and len(nbs(v)-D)>=2
                            if not exposure or add(v,e) in D: mask.add(v)
                            if not exposure and add(v,e) not in D: slots.append(v)
                    for b in slots: assert all(g[x]==0 for x in nbs(b))
                    for b in B: assert all(abs(g[b]-g[a])==1 for a in nbs(b))
                    for sg in product([-1,1],repeat=len(slots)):
                        g.update(zip(slots,sg))
                        ds=holes(g,mask)
                        assert set(map(frozenset,ds))==set(map(frozenset,parts))
                        out=g.copy()
                        for D in ds:
                            for v in D:
                                w=(v[0]-e[0],v[1]-e[1])
                                out[v]=1-g[w] if w in D else 1
                        assert all(out[x]==h[x] for x in order)
                        c['inversions']+=1
    print('free A',len(A),'incident B',len(B),dict(sorted(c.items())))
    return c
def compare():
    cases=0
    for I,J in [((-2,2),(-2,3)),((-2,2),(-1,2)),((-3,2),(-2,3))]:
        for p in (0,1):
            L=lambda t,u:t[0]+(u-t[0])%2
            H=lambda t,u:t[1]-(t[1]-u)%2
            for x in range(L(I,p),I[1]+1,2):
                for y in range(L(J,p),J[1]+1,2):
                    if x>=y: continue
                    seq=[(max(x-t,L(I,p+t)),min(y+t,H(J,p+t))) for t in range(16)]
                    assert all(a<b for a,b in seq) and max(v[1] for v in seq)==J[1]
                    assert all(abs(u[i]-v[i])==1 for u,v in zip(seq,seq[1:]) for i in range(2))
                    cases+=1
    print('ordered ramps',cases)
if __name__=='__main__':
    compare()
    u=check(nbs((1,0)))
    v=check({(0,0),(2,0),(4,0),(1,1)})
    assert v['several']>0 and u['deep']>0
    print('Finite diagnostics passed. No finite test establishes the limiting theorem.')
