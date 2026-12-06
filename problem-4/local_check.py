"""Independent finite check of all local support types in the weight-three obstruction."""
from itertools import product,combinations
from collections import Counter
from functools import lru_cache
import json

def wt(u): return sum(bool(x) for x in u)
def mul(u,v): return tuple(x^y for x,y in zip(u,v))
def anti(u,v): return sum(bool(x and y and x!=y) for x,y in zip(u,v))%2==1

def clique_counts(V,ok):
    adj=[{j for j in range(i+1,len(V)) if ok(v,V[j])} for i,v in enumerate(V)]
    counts=Counter()
    def visit(indices,k):
        counts[k]+=1
        for i in indices:
            visit(indices&adj[i],k+1)
    visit(set(range(len(V))),0)
    return dict(sorted(counts.items()))

def center(k):
    P=(3,)*k+(0,)
    W=[w for w in product(range(4),repeat=k+1)
       if anti(w,P) and max(wt(w),wt(mul(w,P)))<=3]
    # Full enumeration on k+2 sites separately confirms the one-exterior-site bound.
    extended=P+(0,)
    assert not any(anti(w,extended) and max(wt(w),wt(mul(w,extended)))<=3
                   and all(w[k:]) for w in product(range(4),repeat=k+2))
    if k==2:
        # Pick a single word touching each different external site.
        S=sorted(set(w[:-1] for w in W if w[-1]))
        C=clique_counts(S,anti)
        assert max(C)<5
        return dict(types=len(S),cliques=C)
    # A different outer site for every pair selected. The outside basis
    # of a neighbour parity may be fixed to Z independently for each pair.
    V=set()
    for u,v in combinations(W,2):
        B=mul(u,v)
        if B[-1]!=3 or wt(B)!=3 or wt(mul(P,B))>3 or not anti(u,v):
            continue
        V.add(tuple(sorted((u[:-1],v[:-1]))))
    C=clique_counts(sorted(V),lambda a,b:all(anti(x,y) for x in a for y in b))
    assert max(C)<4
    return dict(types=len(V),cliques=C)

def singleton(k):
    # An extra is absent (-1), a Z on another endpoint (0..k-1,
    # including a distinct possible choice outside the class, k),
    # or one of the three Pauli axes on a labelled auxiliary.
    # Enumerate with auxiliary labels in order of first use.
    counts=Counter()
    def visit(seq,na):
        i=len(seq)
        if i==k:
            counts['aux' if all(isinstance(x,tuple) for x in seq) else
                   'cycle' if sorted((x for x in seq if isinstance(x,int)))==list(range(k))
                   else 'other']+=1
            return
        choices=[-1]+[j for j in range(k+1) if j!=i]+[(j,t) for j in range(na+1) for t in range(3)]
        for a in choices:
            def ok(j,b):
                aux=isinstance(a,tuple) and isinstance(b,tuple) and a[0]==b[0] and a[1]!=b[1]
                return ((a==j)+(b==i)+int(aux))%2==1
            if all(ok(j,b) for j,b in enumerate(seq)):
                visit(seq+[a],max(na,a[0]+1) if isinstance(a,tuple) else na)
    visit([],0)
    return dict(counts)

if __name__=='__main__':
    small={k:singleton(k) for k in range(3,7)}
    assert small[3]==dict(aux=6,cycle=2) and not any(small[k] for k in range(4,7))
    print(json.dumps(dict(center2=center(2),center3=center(3),one_axis=small),indent=2))
