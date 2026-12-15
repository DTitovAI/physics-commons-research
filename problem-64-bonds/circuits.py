"""Separate four-port test via 2-factors, edge unions and translated polynomials."""
from itertools import product, permutations, combinations_with_replacement
from math import comb
from collections import Counter

def require(ok):
    if not ok:
        raise ArithmeticError("circuit check failed")

def labelled(k):
    # Orient a 4-regular graph by Euler tours, then split the 2-in/2-out
    # digraph by alternating its bipartite incidence cycles.
    V=range(k)
    factors={tuple(sorted(tuple(sorted((i,p[i]))) for i in V))
             for p in permutations(V) if all(p[i]!=i for i in V)}
    return {tuple(sorted(a+b)) for a,b in combinations_with_replacement(factors,2)}

def representatives(k):
    g=labelled(k)
    print(k,"sites,",len(g),"labelled graphs")
    while g:
        G=min(g)
        orbit={tuple(sorted(tuple(sorted((p[x],p[y]))) for x,y in G))
               for p in permutations(range(k))}
        require(orbit<=g)
        g.difference_update(orbit)
        yield G

def test(k,G):
    w=[[j for j,e in enumerate(G) if i in e] for i in range(k)]
    require(all(len(a)==4 for a in w))
    def number(state):
        cc=list(range(2*k))
        for a,t in zip(w,state):
            x,y,z,h=a[0],a[t],*sorted(a[1:t]+a[t+1:])
            for i,j in [(x,y),(z,h)]:
                r,s=cc[i],cc[j]
                if r!=s:
                    cc=[r if u==s else u for u in cc]
        return len(set(cc))
    H={t:number(t) for t in product((1,2,3),repeat=k)}
    pairs={tuple(sorted((c,H[u]))) for t,c in H.items()
           for u in product(*[sorted({1,2,3}-{x}) for x in t])}
    def mul(a,b):
        z=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                z[i+j]+=x*y
        return z
    def power(v,d):
        f=[1]
        for _ in range(d):
            f=mul(f,[v,1])
        return f
    def add(z,f,wt):
        for i,t in enumerate(f):
            z[i]+=wt*t
    x=[0]*(3*k+1)
    for a,c in Counter(H.values()).items():
        add(x,power(3,k+a),c)
    for a,b in pairs:
        y=x[:]
        for e in [a,b]:
            add(y,mul(power(3,e),power(5,k)),-1)
        require(y[0]>0 and min(y)>=0)
    return len(pairs)

if __name__=="__main__":
    for k,size in [(4,4),(5,7),(6,24)]:
        tests=[test(k,g) for g in representatives(k)]
        require(len(tests)==size)
        print(len(tests),"representatives,",sum(tests),"loop-count pairs, strict")
