"""Exact small-instance verification, Python 3.10+, standard library."""
from functools import lru_cache
from itertools import product
from fractions import Fraction as F
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions are required")
labels = tuple(product(range(2), repeat=3))
tables = tuple(product(range(2), repeat=6))

def w(y):
    a,b,c = y
    return c*(1-b), a*(1-c), b*(1-a)

def answer(t):
    ok = [y for y in labels if all(t[2*i+s]==y[i] for i,s in enumerate(w(y)))]
    assert len(ok)==1
    return ok[0]

lab = {t:answer(t) for t in tables}
assert set(Counter(lab.values()).values())=={8} and len(set(lab.values()))==8
assert all(sum(w(y))==int(len(set(y))>1) for y in labels)
for y,z in product(labels,repeat=2):
    if y!=z:
        assert any(w(y)[i]==w(z)[i] and y[i]!=z[i] for i in range(3))

@lru_cache(None)
def best(cell, left):
    if not cell:
        return 0
    stop = max(Counter(lab[t] for t in cell).values())
    scores = [stop]
    for i in left:
        for x in range(2):
            scores.append(sum(best(tuple(t for t in cell if t[2*i+x]==bit),
                                   tuple(j for j in left if j!=i))
                              for bit in range(2)))
    return max(scores)

def cyclic(t, i, coin):
    R = t[2*i:] + t[:2*i]
    a = R[0]
    if a==0:
        b = R[2]
        c = R[4+b]
    else:
        c = R[4]
        b = R[2+1-c]
    y = (coin if (b,c)==(0,1) else a, b, c)
    return y[3-i:]+y[:3-i]

def prob(t):
    return F(sum(cyclic(t,i,coin)==lab[t] for i in range(3) for coin in range(2)),6)

active = tuple(t for t in tables if any(w(lab[t])))
assert len(active)==48
for i,x in product(range(3),range(2)):
    cell = [t for t in tables if (t[2*((i+1)%3)],t[2*((i+2)%3)])==(x,1-x)]
    assert len(cell)==16
    for t in cell:
        k = 2*i+1-x
        twin = t[:k]+(1-t[k],)+t[k+1:]
        assert t in active and twin in cell and lab[t]!=lab[twin]
for t in tables:
    assert prob(t)==(F(5,6) if t in active else 1)
for prior,value in [(tables,F(7,8)), (active,F(5,6))]:
    score = best(prior,(0,1,2))
    assert F(score,len(prior))==value==sum(map(prob,prior))/len(prior)
    print("Optimal wiring",score,"of",len(prior),"=",value)
print("Joint test: 64/64. Worst-case wiring:",min(map(prob,tables)))
print("PASS")
