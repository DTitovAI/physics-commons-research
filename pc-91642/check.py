"""Finite controls for the orbit-graph lemma and sphere-cover argument."""
from itertools import combinations
from math import factorial
from fractions import Fraction

def partitions(v,d):
    if not v:
        yield ()
        return
    i=min(v)
    for b in combinations(sorted(v-{i}),d-1):
        a=frozenset((i,)+b)
        for t in partitions(v-a,d):
            yield (a,)+t

def subset_sums(parts):
    r={0}
    for b in parts:
        w=sum(1<<i for i in b)
        r |= {s|w for s in r}
    return r

def check_cut(left,right,x):
    adj={}
    for u,p in enumerate(left):
        for v,q in enumerate(right):
            for e in p&q:
                if e!=x:
                    adj.setdefault(u,set()).add(-1-v)
                    adj.setdefault(-1-v,set()).add(u)
    i=next(u for u,p in enumerate(left) if x in p)
    j=next(-1-v for v,q in enumerate(right) if x in q)
    def reach(i):
        seen={i}
        todo=[i]
        while todo:
            for v in adj.get(todo.pop(),()):
                if v not in seen:
                    todo.append(v)
                    seen.add(v)
        return seen
    l,r=reach(i),reach(j)
    assert not l&r
    assert len(l&{0,-1})==len(r&{0,-1})==1

def test_graph():
    pairs=bridges=0
    for n in range(4,10):
        V=frozenset(range(n))
        # Singleton left 0, singleton right 1, marked label 2.
        for d in range(2,n-1):
            if (n-1)%d:
                continue
            def data(j):
                for t in partitions(V-{j},d):
                    p=(frozenset([j]),)+t
                    yield p,subset_sums(p)
            right=list(data(1))
            for p,s in data(0):
                for q,t in right:
                    pairs+=1
                    # Every possible indicator difference for this marked edge.
                    if any((m&7)==5 and m-4 in t for m in s):
                        check_cut(p,q,2)
                        bridges+=1
    assert 0<bridges<pairs
    print("Orbit partition pairs:",pairs)
    print("Bridge instances with admissible indicators:",bridges)

def test_affine():
    count=0
    for p in (5,7,11,13):
        for mask in range(1,2**(p-1)-1):
            T={j for j in range(1,p) if mask>>(j-1)&1}
            if not any({a*x%p for x in T}==T for a in range(2,p)):
                continue
            assert sum(T)%p==0
            # Check that no affine map moving 0 preserves either set.
            for U in (T,T|{0}):
                assert all({(a*x+b)%p for x in U}!=U
                           for a in range(1,p) for b in range(1,p))
            count+=1
    assert count>0
    print("Affine prime-field invariant selections:",count)

def rank(A):
    a=[list(map(Fraction,row)) for row in A]
    i=0
    for j in range(len(a[0])):
        u=next((k for k in range(i,len(a)) if a[k][j]),None)
        if u is None:
            continue
        a[i],a[u]=a[u],a[i]
        for k in range(i+1,len(a)):
            c=a[k][j]/a[i][j]
            a[k]=[v-c*w for v,w in zip(a[k],a[i])]
        i+=1
    return i

def test_sphere():
    possibilities=[(n,h) for n in range(4,10) for h in (12,24,60)
                   if h%(n*(n-1))==0 and factorial(n)%h==0]
    assert possibilities==[(4,12),(4,24),(5,60),(6,60)]
    checks=0
    for p in (3,5):
        for mask in range(1,2**p-1):
            T={j for j in range(p) if (mask>>j)&1}
            shifts=[{(i+h)%p for i in T} for h in range(p)]
            assert {(-j)%p for j in T} in shifts
            assert rank([[int(j in s) for j in range(p)] for s in shifts])==p
            checks+=1
    # Reflection symmetry cannot be assumed for general primes.
    T={0,1,3}
    assert all({(a-i)%7 for i in T}!=T for a in range(7))
    # A composite modulus can also lose circulant rank.
    assert rank([[int((i-j)%4 in (0,2)) for j in range(4)] for i in range(4)])<4
    print("Degree and group order pairs:",possibilities)
    print("Prime-cycle subset rank and reflection checks:",checks)
    print("Controls at moduli 7 and 4 passed.")

if __name__=='__main__':
    test_graph()
    test_affine()
    test_sphere()
