"""Separate local test via the residual graph after choosing two Pauli columns.
Here the colors at all remaining positions are inferred from graph components.
"""
from itertools import product,combinations
from collections import Counter
from pathlib import Path
import json
if not __debug__: raise RuntimeError('assertions required')
def pairs(I): return combinations(sorted(I),2)
def meet(x,y):return bool(set(x)&set(y))
def flip(a,b):return bool(a and b and a!=b)
def anticommutes(u,v):return flip(u[0],v[0])^flip(u[1],v[1])
def stars():
    for l,r in product(range(2),repeat=2):
        for a,b in product(range(3),repeat=2):
            if max(a,b)+l+r>2:continue
            U=[(0,2),(1,3)]+l*[(0,3)]+r*[(1,2)]
            U.extend((0,4+i) for i in range(2-l))
            U.extend((1,4+i) for i in range(a))
            U.extend((1,6+i) for i in range(2-r-a))
            U.extend((8+i,2) for i in range(2-r))
            U.extend((8+i,3) for i in range(b))
            U.extend((10+i,3) for i in range(2-l-b))
            yield U
def check(G):
    n=len(G)
    I=set(range(n))
    pair=set(pairs(I))
    line={p for p in pair if meet(G[p[0]],G[p[1]])}
    base=[(1,1),(2,2)]
    possible=[]
    for e in G[2:]:
        opts=[]
        for c in product(range(4),repeat=2):
            if max(e)>=4 and c[0]*c[1]:continue
            if all(anticommutes(c,w)==meet(e,f) for w,f in zip(base,G[:2])):
                opts.append(c)
        possible.append(opts)
    ext={j:{i for i,e in enumerate(G) if j in e} for j in (set(sum(G,()))-set(range(4)))}
    square=set(); corn=set()
    for a,b in pairs(I):
        if not meet(G[a],G[b]):continue
        u,v=set(G[a])^set(G[b])
        for j in set(sum(G,()))-(set(G[a])|set(G[b])):
            if any(set(e)=={j,u} for e in G) and any(set(e)=={j,v} for e in G):
                square.update(G[a]+G[b]);corn.add((a,b))
    cap=Counter()
    for tail in product(*possible):
        V=base+list(tail)
        resid=line^{(i,j) for i,j in pair if anticommutes(V[i],V[j])}
        active=set(sum(resid,()))
        if any(V[i][0]*V[i][1] for i in active): continue
        free=[i for i in I-active if not V[i][0]*V[i][1]]
        # Overestimate on isolated indices. Each may have its own fresh position.
        signatures=[{free[j] for j in range(len(free)) if mask>>j&1} for mask in range(1<<len(free))]
        while active:
            root=min(active)
            c={root}
            for _ in I: c.update([j for e in resid if c.intersection(e) for j in e])
            active-=c
            parts={frozenset(c-{j for e in resid if i in e for j in e if j!=i}) for i in c}
            if len(parts)>3 or sum(map(len,parts))!=len(c):break
            for h in parts: signatures.append(c-h)
            if len(parts)<3:signatures.append(c)
        else:
            attainable=[x^y for x in signatures for y in signatures]
            if any(e not in attainable and
                   sum((u<8)!=(v<8) and (e|f) in attainable for v,f in ext.items())<3-len(e)
                   for u,e in ext.items()):continue
            for t in range(2):
                L={(i,j) for i,j in line if flip(V[i][t],V[j][t])}
                cap[len(L)]+=1
                assert len(L)<=6 and len(L-corn)<=4
                if len(L)>4:assert all((set(G[i])&set(G[j]))<=square for i,j in L)
                if len(L)==4:assert any(all(i in e for e in L) for i in I) or L<=corn
    return cap
def shape(f):
    J=json.loads(f.read_text())
    V={tuple(t['site']):t['paulis'][0][-2] for t in J['vertex']}
    M=len(V); K=J['cell']
    assert len(set(V.values()))==M and all(t['paulis']==[[0,0,0,V[tuple(t['site'])],'Z']] for t in J['vertex'])
    count=Counter(); L={}
    for t in J['edge']:
        x=tuple(t['site']);d='xyz'.index(t['dir'])
        y=tuple((v+(a==d))%K[a] for a,v in enumerate(x))
        g=tuple((v+(a==d))//K[a] for a,v in enumerate(x))
        P={tuple(h[:4]):h[4] for h in t['paulis']}
        assert len(P)==len(t['paulis'])<=4
        for site,shift,sgn in [(x,(0,0,0),1),(y,g,-1)]:
            s=P.pop(shift+(V[site],))
            assert s in 'XY'
            count[site,s]+=1
            L[site,d,sgn]=s
        assert all(h[-1] not in V.values() for h in P)
    assert len(count)==2*M and set(count.values())=={3}
    def move(p,d,t):
        return tuple((v+(d==j)*t)%k for j,(v,k) in enumerate(zip(p,K)))
    covered=set()
    for x in V:
        for i,j in combinations(range(3),2):
            A=[x,move(x,i,1),move(move(x,i,1),j,1),move(x,j,1)]
            if all(L[v,i,s]==L[v,j,t] for v,s,t in zip(A,[1,-1,-1,1],[1,1,-1,-1])):
                covered.update((v,L[v,i,s]) for v,s in zip(A,[1,-1,-1,1]))
    free=2*M-len(covered)
    assert 2*J['qubits_per_cell']==4*M+free
    print(f.parent.name,'M',M,'split vertices outside squares',free,'Q',J['qubits_per_cell'])
if __name__=='__main__':
    count=Counter()
    for m,U in enumerate(stars(),1):count.update(check(U))
    print(m,'oriented stars, residual test',sorted(count.items()))
    for d in ['submission','calibration']:shape(Path(__file__).resolve().parent/d/'encoding.json')
