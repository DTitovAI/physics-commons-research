"""Exact finite pad checks. Run with assertions enabled."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import Counter
assert __debug__

def tv(p,q):
    return sum(abs(p[t]-q[t]) for t in set(p)|set(q))/2

def lift(n,target,weights,den):
    # Joint pad probability from weights on the modular sum.
    out=Counter()
    for u in product(range(den), repeat=n):
        v=sum(u)%den
        out[u]=weights[v]/den**(n-1)
    assert sum(out.values())==1
    for omit in range(n):
        marginal=Counter()
        for u,z in out.items():
            marginal[u[:omit]+u[omit+1:]]+=z
        assert set(marginal.values())=={F(1,den**(n-1))}
    assert tv(out,Counter({u:F(1,den**n) for u in out}))==target
    return out

for n in (2,3):
    K=2**n
    for k in range(n+1):
        for correct in range(2**k):
            law=[F(2**k,K) if i%(2**k)==correct else F(0) for i in range(K)]
            d=lift(n,1-F(1,2**k),law,K)
            assert all(sum(u)%(2**k)==correct for u,v in d.items() if v)
    for w in (F(0),F(1,9),F(1,2),F(1)):
        cost=F(0)
        for mask in product((0,1), repeat=n):
            k=sum(mask)
            cost+=w**k*(1-w)**(n-k)*(1-F(1,2**k))
        assert cost==1-(1-w/2)**n
        if w:
            for delta in (F(0),w**n/(2*K),w**n/K,F(1)):
                b=min(delta/w**n,F(1,K))
                E=F(0)
                for x in range(K):
                    law=[F(1,K)]*K
                    law[x]-=b
                    law[(x+1)%K]+=b
                    d=lift(n,b,law,K)
                    E+=w**n*sum(v for u,v in d.items() if sum(u)%K==x)
                assert E==max(0,w**n-K*delta)
    print("arity",n,"proper pad marginals, decoding cost and exclusion optimum verified")
# Two different requested settings must use one joint law. A row with a
# baseline zero can be allocated a point on the continuous circle, whereas
# conditioning a discrete uniform distribution on an empty subset fails.
f=Counter({(0,0):F(1,2),(0,1):F(1,2)})
g=f.copy()
g[0,0]-=F(1,5)
g[1,1]+=F(1,5)
assert tv(f,g)==F(1,5)
assert sum(v for (a,b),v in g.items() if a)==F(1,5)
assert sum(v for (a,b),v in g.items() if b)==F(7,10)
print("common prospective-outcome table with a baseline zero verified")
