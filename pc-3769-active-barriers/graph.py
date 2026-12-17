"""Exact gate graph, bit j corresponds to site j starting at zero."""
from itertools import combinations
from collections import defaultdict, Counter
from functools import lru_cache

def sector(x):
    return (bin(x).count("1"),sum(i for i in range(x.bit_length()) if x>>i&1))

blocks=defaultdict(list)
for x in range(64):
    blocks[sector(x)].append(x)
moves={x:[y for y in blocks[sector(x)] if y!=x] for x in range(64)}

def data(n,first=4):
    p=[0]
    for j in range(n-1):
        p.append(p[-1]+(9-first if j%2 else first))
    return p,p[-1]+1,sum(1<<i for i in p)

def neighbors(x,L):
    for i in range(L-5):
        a=x>>i&63
        for b in moves[a]:
            yield x^((a^b)<<i),i,a,b

def explore(n,first=4):
    p,L,x=data(n,first)
    queue=[x]
    seen={x}
    for t in queue:
        for y,*_ in neighbors(t,L):
            if y not in seen:
                seen.add(y)
                queue.append(y)
    return queue

def code(p,x):
    a=0
    r=[]
    for i in p:
        a+=(x&-x).bit_length()-1-i
        r.append(a)
        x&=x-1
    assert r[-1]==x==0
    return tuple(r[:-1])

if __name__=='__main__':
    for first in (4,5):
        for n in range(2,11):
            p,L,_=data(n,first)
            if L<6: continue
            states=explore(n,first)
            c=[code(p,x) for x in states]
            three=max(sector(a)[0] for x in states for _,i,a,b in neighbors(x,L))
            print(n,first,len(c),three, [max(z) for z in zip(*c)])
            if n==5: print(' '.join(''.join(map(str,t)) for t in sorted(c)))
