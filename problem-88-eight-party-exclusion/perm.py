from itertools import combinations,permutations,product
from collections import Counter
from functools import lru_cache
from math import factorial,prod
import sys

def parse(row):
    L,R=row.split('|')
    n,k,*left=map(int,L.split())
    assert len(left)==n
    return k,tuple(left),tuple(map(int,R.split()))

def partition(k,L,R):
    left=[sum(((t>>j)&1)<<i for i,t in enumerate(L)) for j in range(k)]
    right=[sum(((t>>j)&1)<<i for i,t in enumerate(R)) for j in range(k)]
    code={}
    for i in range(k):
        key=tuple(sorted(((left[i]^left[j]).bit_count(),(right[i]^right[j]).bit_count()) for j in range(k)))
        code.setdefault(key,[]).append(i)
    return [code[v] for v in sorted(code)]

@lru_cache(4096)
def mapping(order):
    k=len(order)
    out=[0]*(1<<k)
    for i in range(1,1<<k):
        out[i]=out[i&(i-1)] | (1<<order.index((i&-i).bit_length()-1))
    return tuple(min(x,((1<<k)-1)^x) for x in out)

def normal(k,L,R):
    parts=partition(k,L,R)
    if prod(factorial(len(g)) for g in parts)>180:
        parts=[[j] for g in parts for j in g]
    best=None
    for blocks in product(*(permutations(g) for g in parts)):
        order=sum(blocks,())
        assert tuple(sorted(order))==tuple(range(k))
        m=mapping(order)
        z=(k,tuple(sorted(m[i] for i in L)),tuple(sorted(m[i] for i in R)))
        if best is None or z<best:best=z
    return best

if __name__=='__main__':
    stats=Counter();classes=set()
    for name in sys.argv[1:]:
        for row in open(name):
            if not row.endswith('\n'):continue
            k,L,R=parse(row)
            stats[prod(factorial(len(g)) for g in partition(k,L,R))]+=1
            classes.add(normal(k,L,R))
    print('total',sum(stats.values()),'representatives',len(classes),'frequencies',stats.most_common(14))
