"""Finite stress tests for PC-1530. No sampling estimate of the infinite tail."""
from fractions import Fraction as F
from functools import lru_cache
from random import Random
from itertools import product

def graph(n,edges):
    nbr=[set() for _ in range(n)]
    for a,b in edges:
        nbr[a].add(b)
        nbr[b].add(a)
    return nbr

def allsets(left,nbr):
    if not left:
        yield frozenset()
        return
    x=min(left)
    yield from allsets(left-{x},nbr)
    for y in sorted(nbr[x]&left):
        for q in allsets(left-{x,y},nbr):
            yield q|{(x,y)}

def solve(nbr,v,c):
    @lru_cache(None)
    def best(left):
        if not left:
            return (0,())
        x=min(left)
        val,q=best(left-{x})
        ans=(val+v[x],q)
        for y in sorted(nbr[x]&left):
            val,q=best(left-{x,y})
            t=(val+c[x,y],((x,y),)+q)
            assert t[0]!=ans[0]
            ans=min(ans,t)
        return ans
    return frozenset(best(frozenset(range(len(v))))[1])

def walk(pair,x,col):
    seen={x}
    trace=[]
    while True:
        step=[e for e in pair[col]-pair[1-col] if x in e]
        assert len(step)<=1
        if not step:
            return trace,x,col,False
        e=step[0]
        y=sum(e)-x
        if y in seen:
            return trace,x,col,True
        trace.append((e,col))
        seen.add(y)
        x,col=y,1-col

def test(nbr,v,costs,T):
    pair=tuple(solve(nbr,v,c) for c in costs)
    n=len(v)
    def good(e):
        a,b=e
        return max(v[t] for t in nbr[a]|nbr[b])<=T
    edits={}
    tests=cyc=bad=0
    for x,col in product(range(n),range(2)):
        path,_,_,loop=walk(pair,x,col)
        j=0
        for i,(e,k) in enumerate(path):
            if not good(e):
                bad+=1
                continue
            if (e,k) not in edits:
                c=costs[k].copy()
                for f in c:
                    if set(e)&set(f):
                        c[f]=4*T+1
                ans=solve(nbr,v,c)
                assert ans==pair[k]-{e}
                new=list(pair)
                new[k]=ans
                edits[e,k]=new
            prefix,y,w,back=walk(edits[e,k],x,col)
            assert not back and prefix==path[:i] and w==k and y in e
            assert sum(good(f) for f,_ in prefix)==j
            assert e in {tuple(sorted((y,z))) for z in nbr[y]}
            j+=1
            tests+=1
            cyc+=int(loop)
    return tests,cyc,bad

# All ordered pairs of matching sets on a 6-cycle with an extra edge.
edges=sorted({tuple(sorted((i,(i+1)%6))) for i in range(6)}|{(0,3)})
nbr=graph(6,edges)
sets=list(allsets(set(range(6)),nbr))
def realize(q):
    return {e:(1 if e in q else 30) for e in edges}
counts=[0,0,0]
for A,B in product(sets,repeat=2):
    row=test(nbr,[8]*6,(realize(A),realize(B)),10)
    counts=[x+y for x,y in zip(counts,row)]
assert counts[1]>0
print("ordered pairs, prefix tests, cycle tests:",len(sets)**2,*counts[:2])

# Odd torus, shared coordinates, signed costs and high neighbours.
rng=Random(1530)
edges=sorted({tuple(sorted((3*i+j,3*((i+a)%3)+(j+b)%3)))
              for i,j in product(range(3),repeat=2) for a,b in ((0,1),(1,0))})
nbr=graph(9,edges)
scale=1<<(len(edges)+10)
counts=[0,0,0]
for r in range(100):
    v=[rng.randint(-4,8)*scale+(1<<x) for x in range(9)]
    if r%2:
        v[r%9]+=20*scale
    def fresh():
        return {e:rng.randint(-9,16)*scale+(1<<(9+i)) for i,e in enumerate(edges)}
    a,b=fresh(),fresh()
    for e in edges:
        if rng.randrange(2):
            b[e]=a[e]
    row=test(nbr,v,(a,b),9*scale)
    counts=[x+y for x,y in zip(counts,row)]
assert counts[0] and counts[2]
print("torus samples, prefix tests, cycle tests, bad steps:",100,*counts)

# Two-point law analogue of one-coordinate domination including diagonal mass.
for p in (F(1),F(1,2),F(1,10**9)):
    h=F(1,17)
    masses=[1-h,h]
    for a,b in product(range(2),repeat=2):
        q=p*masses[a]*masses[b]+(1-p)*(a==b)*masses[b]
        out=(a==1)*masses[b]
        assert p*h*out<=q
print("exact diagonal-mixture domination: OK")
