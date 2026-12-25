"""Exact local checks and scalar summation tests, standard Python 3."""
from fractions import Fraction as F
from itertools import combinations
from math import comb

def edges(t):
    return frozenset(combinations(t,2))

def inspect(n):
    V=range(n)
    pairs=list(combinations(V,2))
    complete=frozenset(pairs)
    triangles=[edges(t) for t in combinations(V,3)]
    seen={complete}
    todo=[complete]
    drift=overlap=triple=double=joint=0
    while todo:
        G=todo.pop()
        nb=[{u for u in V if tuple(sorted((u,v))) in G} for v in V]
        T=[t for t in triangles if t<=G]
        Y={(u,v):len(nb[u]&nb[v]) for u,v in pairs}
        Q=len(T)
        assert sum(Y[e] for e in G)==3*Q
        if not Q:
            continue
        for t in T:
            if G-t not in seen:
                seen.add(G-t)
                todo.append(G-t)
        for u,v in pairs:
            # Compute the one-step decrease directly for every possible move.
            common=nb[u]&nb[v]
            actual=sum(len(common)-sum(tuple(sorted((u,w))) not in t and
                       tuple(sorted((v,w))) not in t for w in common) for t in T)
            single=sum(Y[tuple(sorted((u,w)))]+Y[tuple(sorted((v,w)))] for w in common)
            restored=len(common) if (u,v) in G else 0
            assert actual==single-restored
            assert actual<=2*Q
            joint+=int(actual!=single)
            drift+=1
        # Test families of one, two and three future triangles, allowing
        # shared vertices. Count the hit multiplicities by two methods.
        for k in (1,2,3):
            for family in combinations(T,k):
                H=frozenset.union(*family)
                if len(H)!=3*k:
                    continue
                hits=[len(t&H) for t in T]
                lost=sum(a>0 for a in hits)
                incidence=sum(Y[e] for e in H)
                induced=0
                for v in V:
                    U=[u for u in nb[v] if tuple(sorted((u,v))) in H]
                    induced+=sum(tuple(sorted(e)) in G for e in combinations(U,2))
                assert induced==sum(comb(a,2) for a in hits)
                assert incidence-induced<=lost<=incidence
                assert incidence-induced+hits.count(3)==lost
                triple+=int(3 in hits)
                double+=int(2 in hits)
                overlap+=1
    assert joint and double and triple
    print('K%d graphs %d codegree tests %d nonzero joint corrections %d'%(n,len(seen),drift,joint))
    print('reserved families %d double-hit cases %d triple-hit cases %d'%(overlap,double,triple))

def sums():
    count=0
    for n in (5,9,17,32,48):
        N=comb(n,2)
        h=F(3,N)
        steps=(N-1)//3
        P=[1-i*h for i in range(steps+1)]
        for D in range(n):
            cost=sum(h*min(D,2*n*p)**2/(n*p*p) for p in P[:-1])
            assert cost<=4*D
            count+=1
        # Exact right-endpoint bound on log(1/p_j) via log x <= x-1.
        paid=F()
        for j in range(steps):
            paid+=h/P[j]
            if j:
                assert P[j-1]/P[j]-1==h/P[j]
            assert paid>=1-P[j]
        # Without the decreasing cap the full-degree cost is not O(D)
        # as the terminal density goes to zero.
        if n==48:
            D=n-1
            uncapped=sum(h*D*D/(n*p*p) for p in P[:-1])
            assert uncapped>4*D
    print('degree budget tests',count,'uncapped negative control passed')

if __name__=='__main__':
    assert __debug__
    inspect(6)
    inspect(7)
    sums()
