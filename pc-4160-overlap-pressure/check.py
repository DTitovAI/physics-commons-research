"""Finite exact tests of (6)-(7), conditional on ultrametricity. Python >=3.10."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from collections import Counter

def probability(blocks, a, b):
    # Integrated stable mass formula in Section 5.
    s = sum(blocks)
    return (prod(j*b-a for j in range(1, len(blocks)))
            *prod(j-b for l in blocks for j in range(1, l))
            /prod((j-a for j in range(1, s)), start=F(1)))

def splits(seq, a, b):
    sizes = list(Counter(seq).values())
    den = probability(sizes, a, b)
    weights = []
    for i in range(len(sizes)+1):
        new = sizes+[1] if i == len(sizes) else [x+(i==j) for j,x in enumerate(sizes)]
        w = probability(new, a, b)/den
        assert w == ((len(sizes)*b-a) if i==len(sizes) else (sizes[i]-b))/(len(seq)-a)
        weights.append(w)
    assert min(weights)>0 and sum(weights)==1
    return weights

def options(paths,pars,prefix=()):
    j = len(prefix)
    if j == len(pars)-1:
        yield prefix,F(1)
        return
    labels = [p[j] for p in paths if p[:j]==prefix]
    if not labels:
        yield prefix+(0,)*(len(pars)-1-j),F(1)
        return
    for child,w in enumerate(splits(labels,pars[j],pars[j+1])):
        for q,v in options(paths,pars,prefix+(child,)):
            yield q,w*v

def verify(levels, end):
    pars = (F(0),)+levels
    layer = {((0,)*len(levels),):F(1)}
    for n in range(1,end):
        after={}
        for paths,weight in layer.items():
            add=list(options(paths,pars))
            assert sum(w for _,w in add)==1
            for p in set(paths):
                for j,b in enumerate(levels,1):
                    prob=sum(w for q,w in add if p[:j]==q[:j])
                    size=sum(q[:j]==p[:j] for q in paths)
                    assert n*prob == (1-b)+(size-1)
            for q,w in add:
                assert paths+(q,) not in after
                after[paths+(q,)]=weight*w
        assert sum(after.values())==1
        layer=after
    for j,b in enumerate(levels,1):
        for i,k in combinations(range(end),2):
            assert sum(w for p,w in layer.items() if p[i][:j]==p[k][:j])==1-b
    print("levels",list(map(str,levels)),"replicas",end,"labelled nested partitions",len(layer),"mass 1")
if __name__=='__main__':
    verify((F(1,3),F(4,5)),6)
    verify((F(1,29),F(8,13),F(30,31)),5)
    print("Finite partition probabilities, joins at every prefix and pair marginals agree.")
