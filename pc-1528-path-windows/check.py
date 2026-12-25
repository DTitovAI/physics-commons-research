"""Exact checks of the path estimate. No graph library required."""
from itertools import product
from random import Random
from functools import lru_cache
from collections import Counter

def scores(a,b,w):
    s=[0]
    for i,x in enumerate(b):
        s.append(s[-1]+a[i]-x)
    return s,[r+x-y for r,x,y in zip(s,a,w)]

def gap(h,p,i,t):
    return max(h[i:t])-max(h[p:i])

def tree(h,K,eps,stats):
    m=len(h)
    tested=far=0
    charges=[0]*m
    for j in range(1,K+1):
        c=4**(j-1)
        for p in range(0,m-4*c+1,4*c):
            t=p+4*c
            group=Counter()
            for i in range(p+c,p+3*c):
                delta=gap(h,p,i,t)
                tested+=1
                if abs(delta)>eps:
                    group[p if delta>0 else t-c]+=1
                    far+=1
            for first,n in group.items():
                assert n<=2*c and max(h[first:first+c])+eps<max(h[p:t])
                for k in range(first,first+c):
                    charges[k]+=1
    assert 6*tested>=3*K*m-4*4**K
    assert far<=2*sum(charges)
    assert all(x<=K and x*eps<=max(h)-y for x,y in zip(charges,h))
    stats['path arrays']+=1
    stats['middle cuts']+=tested
    stats['far cuts']+=far

def tree_test():
    stats=Counter()
    for m in range(1,10):
        for h in product((-2,0,1),repeat=m):
            tree(h,2,1,stats)
    r=Random(911)
    for m in (15,16,17,63,64,65,255,256,257,1024):
        for h in ([0]*m,list(range(m)),list(reversed(range(m))),
                  [r.randrange(-10,11) for _ in range(m)],[1000]+[0]*(m-1)):
            tree(h,5,2,stats)
    for m in (4,16,64):
        a=[r.randrange(-6,10) for _ in range(m)]
        b=[r.randrange(-6,10) for _ in range(m-1)]
        w=[r.randrange(-6,10) for _ in range(m)]
        s,h=scores(a,b,w)
        for i in range(m):
            for k in range(m):
                # Directly sum the actual old and new edges on each segment.
                v=17
                if i<=k:
                    diff=sum(a[i:k+1])-sum(b[i:k])-v-w[k]
                else:
                    diff=sum(b[k:i])-sum(a[k+1:i])-v-w[k]
                assert diff==h[k]-s[i]-v
                stats['two-sided exchanges']+=1
            aa=list(a)
            aa[i]+=31
            _,hh=scores(aa,b,w)
            assert hh==[x+31*(k>=i) for k,x in enumerate(h)]
            if i:
                assert gap(hh,0,i,m)-gap(h,0,i,m)==31
                stats['unit-slope cuts']+=1
    print('window and exchange checks',sorted(stats.items()))

if __name__=='__main__':
    tree_test()

def solve(n,E,costs):
    @lru_cache(None)
    def rec(mask):
        if not mask:
            return 0,()
        i=(mask&-mask).bit_length()-1
        sub=mask^(1<<i)
        c,chosen=rec(sub)
        best=(c+costs[i],chosen)
        for j in range(i+1,n):
            if (i,j) in E and sub&(1<<j):
                c,chosen=rec(sub^(1<<j))
                candidate=(c+costs[i,j],chosen+((i,j),))
                assert best[0]!=candidate[0]
                best=min(best,candidate)
        return best
    return set(rec((1<<n)-1)[1])

def graph_test():
    stats=Counter()
    r=Random(1528)
    for L in (3,4):
        n=L*L
        E=set()
        for x,y in product(range(L),repeat=2):
            for h,k in ((1,0),(0,1)):
                E.add(tuple(sorted((x*L+y,((x+h)%L)*L+(y+k)%L))))
        seam={e for e in E if e[1]-e[0] in (L-1,L*(L-1))}
        for trial in range(160):
            cuts=seam if trial%2 else {e for e in sorted(E) if not r.randrange(5)}
            # Distinct subset sums even for signed integer base costs.
            items=list(range(n))+sorted(E)
            scale=1<<len(items)
            a={u:r.randrange(-5,9)*scale+(1<<j) for j,u in enumerate(items)}
            M=solve(n,E,a)
            N=solve(n,E-cuts,a)
            blocked={u for e in cuts&M for u in e}
            F=(M-cuts)-N
            diff=F|(N-M)
            adj={i:set() for i in range(n)}
            for i,j in diff:
                adj[i].add(j)
                adj[j].add(i)
            changed={i for i,j in adj.items() if j}|blocked
            assert len(changed)<=2*(len(F)+len(blocked))
            visited=set()
            for x in range(n):
                if len(adj[x])!=1 or x in visited:
                    continue
                nodes=[x]
                while adj[nodes[-1]]-set(nodes):
                    y,=adj[nodes[-1]]-set(nodes)
                    nodes.append(y)
                assert set(nodes)&blocked
                visited.update(nodes)
                ed=[tuple(sorted(e)) for e in zip(nodes,nodes[1:])]
                if ed[0] not in F:
                    nodes=nodes[1:]
                    ed=ed[1:]
                if ed and ed[-1] not in F:
                    nodes=nodes[:-1]
                    ed=ed[:-1]
                stats['paths']+=1
                if not ed:
                    stats['no full-only internal edge']+=1
                    continue
                assert all((e in F)==(i%2==0) for i,e in enumerate(ed))
                costs=[a[e] for e in ed]
                s,h=scores(costs[::2],costs[1::2],[a[v] for v in nodes[1::2]])
                assert max(h)<=min(z+a[v] for z,v in zip(s,nodes[::2]))
                stats['path endpoints checked']+=len(h)
            assert visited=={u for e in diff for u in e}
            stats['torus comparisons']+=1
    print('two torus parities',sorted(stats.items()))

if __name__=='__main__':
    graph_test()

def long_forced_path():
    # Unique perfect matching on an even path, with two terminal cuts.
    m=64
    n=2*m+4
    edges=[(i,i+1) for i in range(n-1)]
    cut={edges[0],edges[-1]}
    forbidden=10**6
    cost={i:forbidden for i in range(n)}
    cost.update({e:4*(j%2==0) for j,e in enumerate(edges)})
    M=solve(n,set(edges),cost)
    N=solve(n,set(edges)-cut,cost)
    assert M==set(edges[::2]) and N==set(edges[1::2])
    a=[cost[e] for e in edges[2:-1:2]]
    b=[cost[e] for e in edges[3:-2:2]]
    s,h=scores(a,b,[forbidden]*m)
    assert len(a)==m and max(h)-h[0]==4*(m-1)
    assert min(s)+forbidden>=max(h)
    cnt=Counter()
    tree(h,3,1,cnt)
    assert cnt['far cuts']==cnt['middle cuts']==96
    print('forced long path',m,'internal full-only edges,',cnt['far cuts'],'far cuts')

if __name__=='__main__':
    long_forced_path()
