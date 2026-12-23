"""Finite diagnostics. Run python3 -I -B check.py using CPython >= 3.9."""
from itertools import combinations, product
from collections import Counter


def clique(n):
    return [set(range(n)) - {i} for i in range(n)]


def crown(n):
    return [{(1-i//n)*n+j for j in range(n) if j != i % n} for i in range(2*n)]


def cart(a,b):
    return [({u*len(b)+j for u in a[i]} | {i*len(b)+v for v in b[j]})
            for i,j in product(range(len(a)), range(len(b)))]


def folded(k):
    steps = [1 << j for j in range(k-1)] + [(1 << (k-1))-1]
    return [{i ^ s for s in steps} for i in range(1 << (k-1))]


def tests(g):
    if any(len(s & t)%2 for s,t in combinations(g,2)):
        return 1
    for x,a in enumerate(g):
        assert x not in a and all(x in g[u] for u in a)
        for b,B in enumerate(g):
            h = a & B
            if len(h) < 2:
                continue
            for y,c in product(a,B):
                bits = {((v == y) + (1+(v == c)) *
                         (len(g[v] & g[y] & g[c]) + (c in a))) % 2 for v in h}
                if len(bits)>1:
                    return 2
    return 0


def subcliques(labels,L):
    if not labels:
        return
    s = min(labels)
    rest = labels-{s}
    yield frozenset((s,))
    yield from subcliques(rest,L)
    for t in subcliques(rest & L[s],L):
        yield t | {s}


def check(name,g):
    assert tests(g)==0
    states=set()
    hist=Counter()
    cap=[]
    minimal=[]
    for x,a in enumerate(g):
        S=[u&a for j,u in enumerate(g) if j!=x and u&a]
        L={i:{j for j in a-{i} if len(g[i]&g[j])==2} for i in a}
        assert all((j in L[i])==({i,j} in S) for i,j in combinations(a,2))
        minimal.append(sum(len(L[i])==len(a)-1 for i in a))
        cap.append(max(map(len,S))<=4)
        if cap[-1]:
            assert all(L[i]==L[j] for i in a for j in a-{i}-L[i])
            assert all((len(a-L[i])-1)%4==0 for i in a)
        for t in subcliques(a,L):
            states.add((x,t))
            hist[len(t)]+=1
    assert len(set(cap))==len(set(minimal))==1
    assert all(s%2==0 for s in hist.values())

    def step(x,t,i):
        return (i,frozenset([x]+[unique((g[i]&g[j])-{x}) for j in t-{i}]))

    def unique(s):
        assert len(s)==1
        return next(iter(s))

    todo=states.copy()
    counts=Counter()
    while todo:
        seed=todo.pop()
        seen={seed}
        stack=[seed]
        while stack:
            x,t=stack.pop()
            for i in t:
                y,u=step(x,t,i)
                assert (y,u) in states and len(t)==len(u)
                assert step(y,u,x)==(x,t)
                if (y,u) not in seen:
                    seen.add((y,u))
                    todo.remove((y,u))
                    stack.append((y,u))
        m=len(seen)
        t=len(seed[1])
        assert m>=2 and (1 << t)%m==0
        counts[t,m]+=1
    print(name,len(g),minimal[0],int(cap[0]),len(states),sum(counts.values()))


assert __debug__
print("graph order minimal-per-star cap-at-four states components")
for n in (4,6,8,18):
    check("K"+str(n),clique(n))
for n in (6,8):
    check("crown"+str(n),crown(n))
for n,m in [(6,2),(6,4),(6,6),(8,6)]:
    check("K%dxK%d"%(n,m),cart(clique(n),clique(m)))
check("Q5/antipodes",folded(5))
check("Q6/antipodes",folded(6))
assert tests([{(x+1)%5,(x-1)%5} for x in range(5)])==1
symp=[{b-1 for b in range(1,16)
       if bin(a & ((b>>2)|((b&3)<<2))).count("1")%2} for a in range(1,16)]
assert all(len(i&j)==4 for i,j in combinations(symp,2))
assert tests(symp)==2
print("negative controls: C5 fails pair parity, Sp(4,2) fails the bit test")
print("finite checks passed")
