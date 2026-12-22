"""Finite lemma on a bipartite cubic graph of codegree at most two.
The proof describes the cases without a cancelling pair separately.
Python 3.9+, use with assertions enabled.
"""
from itertools import product, combinations
from collections import Counter
if not __debug__: raise RuntimeError("assertions required")
def side(l,r):
    # First and second center in one part have 2-l, 2-r free ends.
    for k in range(min(2-l,2-r)+1):
        if l+r+k<=2:
            yield [(0,5+i) for i in range(2-l)]+[(2,5+i) for i in range(k)]+[(2,7+i) for i in range(2-r-k)]
def graphs():
    for l,r in ((0,0),(1,0),(1,1)):
        for A,B in product(side(l,r),side(r,l)):
            yield [(0,1),(2,3)]+[(0,3)]*l+[(2,1)]*r+A+[(10+b,a+1) for a,b in B]
def anti(u,v):
    return sum(a!=b and a*b!=0 for a,b in zip(u,v))%2
def completions(es):
    # (letter at q, letter at r, additional position or 0, additional letter or 0)
    ws=[(1,1,0,0),(2,2,0,0)]
    used=[0]
    def go():
        i=len(ws)
        if i==len(es):
            yield ws.copy()
            return
        adj=[int(bool(set(e)&set(es[i]))) for e in es[:i]]
        def allowed(w):
            for v,t in zip(ws,adj):
                if anti(w[:2],v[:2])^(w[2]>0 and w[2]==v[2] and w[3]!=v[3])!=t:
                    return False
            return True
        for q,r in product(range(4),repeat=2):
            if not (q or r): continue
            if [anti((q,r),t[:2]) for t in ws[:2]]!=adj[:2]: continue
            if max(es[i])<4 and allowed((q,r,0,0)):
                ws.append((q,r,0,0))
                yield from go()
                ws.pop()
            if q*r: continue
            used.append(0)
            for s in range(1,len(used)):
                for a in range(1,min(used[s]+1,3)+1):
                    w=(q,r,s,a)
                    if allowed(w):
                        old=used[s]
                        used[s]=max(old,a)
                        ws.append(w)
                        yield from go()
                        ws.pop()
                        used[s]=old
            used.pop()
    yield from go()
def external_test(es,ws):
    outs={v for e in es for v in e if v>=4}
    N={v:{i for i,e in enumerate(es) if v in e} for v in outs}
    V=[{i for i,w in enumerate(ws) if w[2]==s and w[3]!=a}
       for s in range(1,len(ws)+1) for a in range(1,4)]+[set()]
    reach=[a^b for a,b in product(V,V)]
    for v in outs:
        if N[v] in reach: continue
        cnt=sum((v<10)!=(u<10) and (N[v]|N[u]) in reach for u in outs)
        if cnt<3-len(N[v]): return False
    return True
def test(es,ws):
    pairs=list(combinations(range(len(es)),2))
    sq=set()
    corners=set()
    for l in combinations(range(len(es)),4):
        d=Counter(v for i in l for v in es[i])
        if set(d.values())=={2} and len(d)==4:
            sq.update(d)
            corners.update(combinations(l,2))
    deg=[]
    for t in [0,1]:
        A={(i,j) for i,j in pairs if ws[i][t]*ws[j][t] and ws[i][t]!=ws[j][t] and set(es[i])&set(es[j])}
        deg.append(len(A))
        if len(A)>4:
            assert len(A)==6 and len(A&corners)>=2
            assert all((set(es[i])&set(es[j]))<=sq for i,j in A)
        else:
            assert len(A)==4 and any(all(i in p for p in A) for i in range(len(es)))
    return deg
def run():
    a=b=0
    cnt=Counter()
    for m,es in enumerate(graphs(),1):
        W=list(completions(es))
        U=[w for w in W if external_test(es,w)]
        for w in U: cnt.update(test(es,w))
        print(m,len(W),len(U))
        a+=len(W)
        b+=len(U)
    print('graphs, local lists, survivors',m,a,b)
    print('capacities on two positions',sorted(cnt.items()))
if __name__=='__main__': run()
