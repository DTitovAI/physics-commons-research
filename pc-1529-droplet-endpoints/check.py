"""Small exact checks of switching identities. No simulation of an infinite limit."""
from itertools import product, combinations
from collections import Counter
from random import Random

def configs(n, edges):
    def generate(free):
        if not free:
            yield frozenset()
            return
        x = min(free)
        for m in generate(free - {x}):
            yield m | {x}
        for i, (a,b) in enumerate(edges):
            if a == x and b in free:
                for m in generate(free - {a,b}):
                    yield m | {n+i}
    return list(generate(set(range(n))))

def test(n,edges,repeat,rng):
    E = range(n, n + len(edges))
    ms = configs(n,edges)
    N = n+len(edges)
    c = Counter()
    def value(J,m):
        return sum(J[i] for i in m)
    for it in range(repeat):
        # Separate subset sums even after deleting one or two coordinates.
        J = [rng.randrange(1,61)*(1<<N) + (1<<i) for i in range(N)]
        costs = [value(J,m) for m in ms]
        def threshold(u,dist):
            a,b=[min((s,i) for i,(m,s) in enumerate(zip(ms,dist)) if (u in m)==flag)
                 for flag in [False,True]]
            return a[0]-b[0]+J[u], ms[a[1]] ^ ms[b[1]]
        for e in E:
            _,P=threshold(e,costs)
            ends=len(P.intersection(range(n)))
            assert ends in (0,2)
            c['edge']+=1
            c['cycle']+=(ends==0)
        for x in range(n):
            K,P=threshold(x,costs)
            assert x in P and len(P.intersection(range(n)))==2
            R=max(J)
            assert -2*R<=K<=3*R
            c['below'] += K<0
            star=[n+i for i,edge in enumerate(edges) if x in edge]
            shifted=[s+3*R*len(m.intersection(star)) for s,m in zip(costs,ms)]
            assert threshold(x,shifted)==(K+3*R,P)
            c['star']+=1
            for e in P.intersection(E):
                at_tie=[s+(K-J[x])*(x in m) for s,m in zip(costs,ms)]
                assert at_tie.count(min(at_tie))==2
                assert threshold(e,at_tie)==(J[e],P)
                c['tie']+=1
        # Reproject the four-plane envelope on integer grids. Half steps
        # and integer degeneracies are treated separately by discarding triples.
        if it<6:
            for x,e in product(range(n),E):
                a={}
                for m,s in zip(ms,costs):
                    i,j=int(x in m), int(e in m)
                    v=s-i*J[x]-j*J[e]
                    a[i,j]=min(a.get((i,j),v),v)
                def project(axis):
                    points={}
                    for k in range(0,81):
                        t=k*(1<<N)
                        groups=[sorted((v+ij[axis]*t,ij) for ij,v in a.items()
                                       if ij[1-axis]==l) for l in (0,1)]
                        if any(len(g)>1 and g[0][0]==g[1][0] for g in groups):
                            continue
                        (v,b),(w,d)=(g[0] for g in groups)
                        if b[axis]==d[axis]:
                            continue
                        u=v-w
                        if 0<=u<=80*(1<<N):
                            points[k]=u
                    return points
                # At every sampled tie verify the inverse using the full envelope.
                for ax in (0,1):
                    for k,u in project(ax).items():
                        t=k*(1<<N)
                        b=[min(v+ij[1-ax]*u for ij,v in a.items() if ij[ax]==f)
                           for f in (0,1)]
                        assert b[0]-b[1]==t
                        c['slice']+=1
    return c

if __name__=='__main__':
    rng=Random(1529)
    grid=sorted({tuple(sorted((i,(i+delta)%9))) for i in range(9)
                 for delta in (3,)} | {(3*j+a,3*j+b) for j in range(3)
                                      for a,b in combinations(range(3),2)})
    assert len(grid)==18
    total=Counter()
    for n,edges,reps in [(5,list(combinations(range(5),2)),50),
                         (6,[(i,(i+1)) for i in range(5)]+[(0,5)],50),
                         (9,grid,12)]:
        c=test(n,edges,reps,rng)
        total.update(c)
        print(n,len(edges),len(configs(n,edges)),reps,sorted(c.items()))
    assert all(total[k] for k in ['star','edge','cycle','below','tie','slice'])
    print('OK',sorted(total.items()))
