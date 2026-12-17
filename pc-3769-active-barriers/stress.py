"""Additional exact checks. No floating point diagonalization used."""
from check import *
from collections import Counter

def signature(s,t):
    k=tuple(sorted((s,t)))
    r=lambda x:int(format(x,'06b')[::-1],2)
    return min(k,tuple(sorted(map(r,k))))

def action(x,L,g):
    return Counter((y,g(a,b)) for y,i,a,b in neighbors(x,L))

def verify(K,x,L,g):
    # Test the unnormalized odd projector Q=2P applied to word x.
    def Q(t):
        c=code(data(8)[0],t)
        if c[3]:return {}
        u=t>>(18*K)&16383
        if u not in W or u==refl(u):return {}
        return {t:1,t^((u^refl(u))<<(18*K)):-1}
    C=Counter()
    for z,b in Q(x).items():
        for edge,u in action(z,L,g).items():
            C[edge]+=b*u
    for (y,s),a in action(x,L,g).items():
        for z,b in Q(y).items():
            C[z,s]-=a*b
    return all(v==0 for v in C.values())

for (e,n),tiles in T.items():
    if n>=3:
        assert set(tiles)<=set(explore(n,e+4))
print("all three/four tiles reachable unpadded")
p8,L,_=data(8)
states=explore(8)
assert all(verify(k,x,L,signature) for x in states for k in range(2))
print("two commutators vanish coefficient by coefficient for",len(states),"words")
bad=sum(not verify(0,x,L,lambda a,b:tuple(sorted((a,b)))) for x in states)
assert bad>0
print("nonzero commutator columns for independent non-reflected symbols",bad)
for n in (12,24,48,96,192):
    # Exact trace that a block contains no marks.
    def no(i):
        if i==n:return 1
        return sum((len(T.get((i%2,k),()))-(8 if i%4==0 and k==4 else 0))*count(i+k)
                   for k in range(1,min(n-i,4)+1))
    count=lru_cache(None)(no)
    print(n,"unmarked rank",count(0),"total",dim(n))
