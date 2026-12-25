"""Finite cross-checks for PC-14516. Run with Python 3, assertions enabled."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial

assert __debug__
B, eps, r = 10**7, F(1,10**8), 10**6
assert B-2 < (2*B-2)*(F(1,2)-eps)
assert 2*B-4 < (2*B-2)*(1-eps)
assert 2*B-2 > (B+1)*eps
assert 2*r < B and 6*r < 2*B and 700**2+2 < r
assert F(3,5)+F(9,50)<1 and 3*F(1,5)+124*5<700
assert (1-1/(1+F(1,2)))/3>F(1,10)
print("Strict power comparisons OK")

def orbits(n):
    return [frozenset((a,n+(a+i)%n,2*n+(a+j)%n) for a in range(n))
            for i,j in product(range(n), repeat=2)]

def all_blocks(n):
    oo = orbits(n)
    vertices = range(3*n)
    for p,q in combinations(range(n*n),2):
        assert not oo[p] & oo[q]
    for orbit in oo:
        assert sorted(v for edge in orbit for v in edge)==list(vertices)
    lipschitz = 0
    prior = {}
    for bits in range(1<<(n*n)):
        triples = set().union(*(o for i,o in enumerate(oo) if bits>>i&1))
        deg = bin(bits).count('1')
        links = [{frozenset(e)-{v} for e in triples if v in e} for v in vertices]
        assert all(len(row)==deg for row in links)
        vals = []
        for x,y in combinations(vertices,2):
            count = len(links[x]&links[y])
            if x//n!=y//n:
                assert count==0
            else:
                assert all(y not in a for a in links[x])
                vals.append(count)
        prior[bits] = vals
        for i in range(n*n):
            if bits>>i&1:
                change=max(abs(a-b) for a,b in zip(vals,prior[bits^(1<<i)]))
                lipschitz=max(change,lipschitz)
        if n==2:
            masks=[sum(1<<v for v in e) for e in triples]
            def ok(m):
                return not any(m&e==e for e in masks)
            @lru_cache(None)
            def greedy(m):
                choices=[m|(1<<v) for v in vertices if not (m>>v&1) and ok(m|(1<<v))]
                if not choices:
                    return Counter({m:F(1)})
                out=Counter()
                for s in choices:
                    for j,p in greedy(s).items():
                        out[j]+=p/len(choices)
                return out
            via_scan=Counter()
            for seq in permutations(vertices):
                cur=0
                for v in seq:
                    if ok(cur|(1<<v)):
                        cur|=1<<v
                via_scan[cur]+=F(1,factorial(3*n))
            assert greedy(0)==via_scan
    assert lipschitz<=2
    print("part size",n,"blocks",len(prior),"max link-count change",lipschitz)
all_blocks(2)
all_blocks(3)
print("All final-set distributions agree for 16 six-vertex blocks")

# Sum over all first five proposal labels and all their triple flags, p=1/2.
# Independently run the Markov proposal recurrence, including rejections.
R=5
law=Counter()
for labels in product(range(3),repeat=R):
    triples=[e for e in combinations(range(R),3) if len({labels[v] for v in e})==3]
    for flags in product(range(2),repeat=len(triples)):
        accepted=set()
        for v in range(R):
            if not any(bit and k==v and i in accepted and j in accepted
                       for (i,j,k),bit in zip(triples,flags)):
                accepted.add(v)
        law[tuple(sum(labels[i]==j for i in accepted) for j in range(3))]+=F(1,3**R*2**len(flags))
rec=Counter({(0,0,0):F(1)})
for _ in range(R):
    nxt=Counter()
    for c,p in rec.items():
        for i in range(3):
            q=F(1,2)**(c[(i+1)%3]*c[(i+2)%3])
            d=list(c)
            d[i]+=1
            nxt[tuple(d)]+=p*q/3
            nxt[c]+=p*(1-q)/3
    rec=+nxt
assert law==rec and sum(law.values())==1
print("All",len(law),"five-proposal count probabilities agree exactly")
