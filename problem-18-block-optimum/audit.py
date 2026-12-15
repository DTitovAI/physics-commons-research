"""Second check on all surviving edge budgets, without either interface filter.
Python 3.10+. Run in this directory with 'python3 audit.py'.
"""
from functools import lru_cache
from collections import Counter
from itertools import product
from math import prod
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import strips as st
if not __debug__:
    raise SystemExit("Run with assertions enabled")

def step_graph(g,T):
    # Count directed increments (1,1), (1,0), (0,1) in the actual strip quotient.
    d,e=g
    def reduce(x,y):
        return (x%d,y-(x//d)*e)
    S={reduce(x,y) for x,y in T}
    assert len(S)==len(T)
    return sum(weight for x,y in S for u,v,weight in ((1,1,2),(1,0,1),(0,1,1))
               if reduce(x+u,y+v) in S)

def histogram(g,n):
    # No best-completion pruning. Count every gap word by its step cost.
    d,e=g
    if d==e:
        def moves(state):
            for v in product((0,1),repeat=d):
                if not any(v) and not any(state):continue
                inc=sum(v[i]*(2*v[i-1]+state[i]+state[i-1]) for i in range(d))
                yield v,sum(v),inc
        initial=(0,)*d
    else:
        def moves(state):
            for j in range(1,6):
                u=state+((0,)*(j-1))
                yield (u+(1,))[-3:],1,2*u[-1]+u[-2]+u[-3]
        initial=(0,0,1)
        n-=1
    @lru_cache(None)
    def hist(x,r):
        if r==0:return Counter({0:1})
        h=Counter()
        for v,a,b in moves(x):
            if a<=r:
                for j,m in hist(v,r-a).items():h[b+j]+=m
        return h
    return hist(initial,n)

def representative(g,T):
    # Relabel by translations and simultaneous sign reversal. On the diagonal
    # exchange x and y as well. Each gives exactly the same infinite strip up to isometry.
    d,e=g
    options=[]
    for swap,sg in product(range(1+(d==e)),(-1,1)):
        W=[[] for _ in range(d)]
        for x,y in T:
            if swap:x,y=y,x
            a,r=divmod(sg*x,d)
            W[r].append(sg*y-a*e)
        if not all(W):return ()
        for i in range(d):
            base=min(W[i])
            V=W[i:]+[[t+e for t in c] for c in W[:i]]
            options.append(tuple(tuple(sorted(y-base for y in c)) for c in V))
    return min(options,key=lambda V:(len(V[0]),V))

def arc(A,B):
    meet=tuple(sum(1<<j for j,y in enumerate(B) if abs(x-y)<=1) for x in A)
    vert=tuple(3<<j for j in range(len(B)-1) if B[j+1]==B[j]+1)
    return meet,vert,len(B)

@lru_cache(40000)
def transition(data,old):
    meet,vert,h=data
    def reach(m):
        z=0
        while m:
            k=m&-m
            z|=meet[k.bit_length()-1]
            m-=k
        return z
    # Each connected component already built induces a hyperedge on the new layer.
    touch,*parts=map(reach,old)
    links=tuple(parts)+vert
    counts=Counter()
    for s in range(1,1<<h):
        a=touch&s
        if not a:continue
        w=111**s.bit_count()*139**(h-s.bit_count())
        rest=s
        pieces=[]
        while rest:
            prev=0
            while prev!=a:
                prev=a
                for e in links:
                    if a&e:a|=s&e
            pieces.append(a)
            rest^=a
            a=rest&-rest
        counts[tuple(pieces)]+=w
    return tuple(counts.items())

def kill(g,V):
    if not V:return 0
    E=[arc(a,b) for a,b in zip(V,V[1:]+(tuple(t+g[1] for t in V[0]),))]
    den=250**(sum(map(len,V))-1)*139
    z={((1<<len(V[0]))-1,):1}
    for r in range(1,31):
        for data in E:
            w=Counter()
            for old,m in z.items():
                for new,p in transition(data,old):w[new]+=m*p
            z=w
        if sum(z.values())<den**r:return r
    raise AssertionError((g,V))

def check(g,n,least,gen):
    H=histogram(g,n)
    found=Counter()
    strips=set()
    words=set()
    for T in gen:
        j=step_graph(g,T)
        assert j>=least and len(T)==n
        key=tuple(sorted(T))
        assert key not in words
        words.add(key)
        found[j]+=1
        strips.add(representative(g,T))
    assert found=={j:t for j,t in H.items() if j>=least}
    print(g,'step weights',sorted(found.items()),'representatives',len(strips),flush=True)
    print('independent disconnection test',sorted(Counter(kill(g,V) for V in sorted(strips)).items()),flush=True)
if __name__=='__main__':
    check((2,2),8,24,st.diagonals(2,8,24))
    check((3,3),16,48,st.diagonals(3,16,48))
    check((3,2),13,33,st.slants(13,33))
