"""Exact checks of finite identities, independent of the asymptotic proof."""
from itertools import combinations, product
from collections import Counter
from fractions import Fraction
from math import lcm

def canon(pairs):
    return tuple(sorted(tuple(sorted(p)) for p in pairs))

def pairings(ids):
    if not ids:
        yield ()
        return
    a,*other=ids
    for b in other:
        for p in pairings([u for u in other if u!=b]):
            yield canon(((a,b),)+p)

def swap(p,i,j):
    d={i:j,j:i}
    return canon((d.get(a,a),d.get(b,b)) for a,b in p)

def force(p,i,j):
    partners={x:y for a,b in p for x,y in ((a,b),(b,a))}
    if partners[i]==j:
        return p
    return swap(p,partners[i],j)

def optimum(labels,p,marks,removed=frozenset()):
    # Two-point finite mark analogue of the sum-mod-one construction.
    rows=[(labels[i],labels[j],1+3*((marks[i]+marks[j])%2))
          for i,j in p if labels[i]!=labels[j] and
          labels[i] not in removed and labels[j] not in removed]
    return max((sum(s*w for s,(_,_,w) in zip(mask,rows))
                    for mask in product(range(2),repeat=len(rows))
                    if len({q for s,(a,b,w) in zip(mask,rows) if s for q in (a,b)})==2*sum(mask)),
               default=0)

def check_forcing():
    ps=list(pairings(range(8)))
    assert len(ps)==105
    targets=set()
    for p in ps:
        for length in (1,2,3):
            targets.update(combinations(p,length))
    for target in sorted(targets):
        counts=Counter()
        for p in ps:
            q=p
            for i,j in target:
                q=force(q,i,j)
            counts[q]+=1
        assert set(counts)=={p for p in ps if set(target)<=set(p)}
        assert len(set(counts.values()))==1
    print("pairings, forced prescriptions with equal preimage counts:",len(ps),len(targets))
    for labels in ((0,0,1,1,2,2,3,3),(0,0,0,1,1,2,2,3),(0,0,0,1,1,1,2,3)):
        graphs=Counter()
        for p in ps:
            g=canon((labels[i],labels[j]) for i,j in p)
            if all(i!=j for i,j in g) and len(set(g))==len(g):
                graphs[g]+=1
        if labels==(0,0,0,1,1,1,2,3):
            assert not graphs
            print("nongraphical control has no simple graph: OK")
            continue
        assert graphs and len(set(graphs.values()))==1
        print("simple graphs, pairing multiplicities:",len(graphs),next(iter(graphs.values())))

def check_kernel():
    labels=(0,0,1,2)
    states=list(product(pairings(range(4)),product((0,1),repeat=4)))
    moves={('id',):Fraction(1,2)}
    moves.update({('t',i,j):Fraction(1,24) for i,j in combinations(range(4),2)})
    moves.update({('r',i,v):Fraction(1,32) for i,v in product(range(4),range(2))})
    den=lcm(*(v.denominator for v in moves.values()))
    counts={m:int(den*v) for m,v in moves.items()}
    assert sum(counts.values())==den
    def step(x,m):
        p,u=x
        if m[0]=='id':
            return x
        k,i,j=m
        if k=='t':
            return swap(p,i,j),u
        return p,u[:i]+(j,)+u[i+1:]
    def transport(a,b):
        if a[0]==b[0]=='t':
            _,i,j=b
            d={i:j,j:i}
            return ('t',*sorted(d.get(v,v) for v in a[1:]))
        if a[0]==b[0]=='r' and a[1]==b[1]:
            return ('id',)
        return a
    nxt={(x,m):step(x,m) for x in states for m in moves}
    for x,a,b in product(states,moves,moves):
        assert nxt[nxt[x,a],b]==nxt[nxt[x,b],transport(a,b)]
    kernel=Counter()
    for x,m in product(states,moves):
        kernel[x,nxt[x,m]]+=counts[m]
    assert all(v==kernel[y,x] for (x,y),v in kernel.items())
    f={x:optimum(labels,*x) for x in states}
    z={x:len(f)*f[x]-sum(f.values()) for x in states}
    h={x:f[x]**2+3*f[x] for x in states}
    lhs=sum(z[x]*h[x] for x in states)
    v=z
    total=0
    for j in range(1,6):
        total=den*total+sum(w*(h[y]-h[x])*(v[y]-v[x]) for (x,y),w in kernel.items())
        v={x:sum(w*v[nxt[x,m]] for m,w in counts.items()) for x in states}
        assert 2*den**j*lhs==total+2*sum(v[x]*h[x] for x in states)
    print("states, two-step transports, exact covariance horizons:",len(states),len(states)*len(moves)**2,5)

def check_local():
    labels=tuple(range(8))
    # Four disjoint one-edge trees in the remainder, one exposed root per tree.
    base=((0,4),(1,5),(2,6),(3,7))
    tests=0
    for u in product((0,1),repeat=8):
        f=optimum(labels,base,u)
        loss=[f-optimum(labels,base,u,{i}) for i in range(4)]
        for p in pairings(range(4)):
            exact=optimum(labels,base+p,u)-f
            local=sum(max(0,1+3*((u[i]+u[j])%2)-loss[i]-loss[j]) for i,j in p)
            assert local==exact
            tests+=1
    print("local insertion gain identities:",tests)

def check_reflection():
    # Use finite prefixes of two nearby Cantor support points.
    t=Fraction(5,11)
    for r in range(2,12):
        a,b=Fraction(2,3),Fraction(2,3)+Fraction(2,3**r)
        s=(t//(b-a))*(b-a)
        assert 0<=t-s<b-a and s<a and b-(a-s)==s+(b-a)
    print("two-support-point propagation arithmetic: OK")

if __name__=='__main__':
    check_forcing()
    check_kernel()
    check_local()
    check_reflection()
