"""Arithmetic check, simultaneous CSS propagation, and small UF stress test."""
from collections import defaultdict, Counter
from itertools import product
from functools import reduce
from operator import xor
from fractions import Fraction as F
from math import factorial

def constant():
    # The log tail weighted from k=2 on is bounded by log(24**3 * 64**3)/4.
    k0=11**3
    k1=77**3
    u=k0**2*k1*24**3*64**3
    assert u < 233000**4
    assert sum(F(1,factorial(i)) for i in range(7))+F(8,7*factorial(7)) < F(272,100)
    r=4*F(272,100)*36*233000*F(1,10**8)
    assert r<F(92,100)
    print('G^4 upper bound',u,'ratio upper bound',r)

def norm(a,b):
    return max(abs(x-y) for x,y in zip(a,b))

def circuit(d):
    # Coordinates below are twice the rotated coordinates.
    def coord(q):
        i,x,y=q
        return x+y+int(i!='D'),x-y
    D={('D',x,y) for x,y in product(range(1,d+1),repeat=2)}
    X={('X',x,y) for x in range(d+1) for y in range(1,d) if (x+y)%2}
    Z={('Z',x,y) for x in range(1,d) for y in range(d+1) if not (x+y)%2}
    assert len(X)==len(Z)==(d*d-1)//2
    corners={'X':[(0,1),(0,0),(1,1),(1,0)],
             'Z':[(0,1),(1,1),(0,0),(1,0)]}
    def nbr(f,r):
        u,v=corners[f[0]][r]
        return ('D',f[1]+u,f[2]+v)
    N={f:{nbr(f,r) for r in range(4)}&D for f in X|Z}
    assert all(len(N[x]&N[z])%2==0 for x in X for z in Z)
    for i in range(1,d):
        assert reduce(xor,(N[f] for f in Z if f[1]==i),set())=={q for q in D if q[1] in (i,i+1)}
    # Pauli-frame masks. Bit j denotes one X subset at fault j, or its
    # Z counterpart in the other independent copy of the calculation.
    B={q:[0,0] for q in D}
    last=defaultdict(int)
    events=[]
    det=[{},{}]
    def fault(loc,targets):
        for subset in range(1,1<<len(targets)):
            bit=1<<len(events)
            events.append((*coord(loc),2*t))
            for j,q in enumerate(targets):
                if subset>>j&1:
                    B[q][0]^=bit
                    B[q][1]^=bit
    def syndrome(f,val):
        s=int(f[0]=='X')
        det[s][(*coord(f),2*t)]=val^last[f]
        last[f]=val
    for t in range(1,d+1):
        for faces in ([X,Z] if t<d else [X]):
            for f in sorted(faces):
                B[f]=[0,0]
                fault(f,[f])
            for q in sorted(D):
                fault(q,[q])
            for i in range(4):
                busy=set()
                for f in sorted(faces):
                    q=nbr(f,i)
                    if q not in D:
                        fault(f,[f])
                        continue
                    assert q not in busy
                    busy.add(q)
                    a,b=(f,q) if f[0]=='X' else (q,f)
                    B[b][0]^=B[a][0]
                    B[a][1]^=B[b][1]
                    fault(f,[a,b])
                for q in sorted(D-busy):
                    fault(q,[q])
            for f in sorted(faces):
                fault(f,[f])
                syndrome(f,B[f][int(f[0]=='X')])
            for q in sorted(D):
                fault(q,[q])
    for q in sorted(D):
        fault(q,[q])
    for f in Z:
        syndrome(f,reduce(xor,(B[q][0] for q in N[f]),0))
    counts=[]
    for sector,record in enumerate(det):
        endpoints=[[] for _ in events]
        for pos,mask in record.items():
            while mask:
                bit=mask & -mask
                endpoints[bit.bit_length()-1].append(pos)
                mask^=bit
        for i,A in enumerate(endpoints):
            assert len(A)<=2
            if A:
                assert all(norm(v,events[i])<=2 for v in A)
            if len(A)==2:
                assert norm(*A)<=2
        counts.append(tuple(Counter(map(len,endpoints))[j] for j in range(3)))
    for q in D:
        mask=B[q][0]
        while mask:
            bit=mask&-mask
            assert norm(coord(q),events[bit.bit_length()-1][:2])<=2
            mask^=bit
    print('d',d,'subsets per CSS sector',len(events),'0,1,2 endpoints',counts)

def stress(path=False):
    # Two squares with boundary leaves. Midpoints use indices >=V.
    edges=[(0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5),(0,6),(5,7)]
    V=8
    boundary={6,7}
    cases=range(1<<len(edges))
    if path:
        V=21
        edges=[(j,j+1) for j in range(V-1)]
        boundary={0,20}
        cases=[sum(1<<j for j in subset) for subset in
               ((0,*range(5,15),19),(0,5,10,15),(0,6,*range(11,17)),(4,9,14,19))]
    n=V+len(edges)
    adj=[set() for _ in range(n)]
    supp=[]
    for i,(a,b) in enumerate(edges):
        adj[V+i].update((a,b))
        adj[a].add(V+i)
        adj[b].add(V+i)
        supp.append({a,b,V+i})
    def join(blocks,related):
        out=[]
        for s in blocks:
            left=[]
            for a in out:
                if related(a,s):
                    s=s|a
                else:
                    left.append(a)
            out=left+[s]
        return out
    def distance(blocks):
        # In half-edge units
        A=[[0 if i==j else 1 if j in adj[i] else 100 for j in range(n)] for i in range(n)]
        for c in blocks:
            for i,j in product(c,c):
                A[i][j]=0
        for k in range(n):
            for i in range(n):
                for j in range(n):
                    A[i][j]=min(A[i][j],A[i][k]+A[k][j])
        return A
    base=distance([])
    def sep(A,i,j):
        return min(A[x][y] for x in supp[i] for y in supp[j])
    def diameter(A,c):
        return max(A[i][j] for i in c for j in c)
    reused=False
    for bits in cases:
        live={i for i in range(len(edges)) if bits>>i&1}
        seeds=reduce(xor,(set(edges[i]) for i in live),set())- boundary
        def valid(c):
            return bool(c&boundary) or len(c&seeds)%2==0
        clusters=[{v} for v in seeds]
        t=0
        A=base
        archived=[]
        for k in range(5):
            if not live:
                break
            m=2**k
            M=2*m-1
            r=3 if k==0 else 6*M
            groups=join([{i} for i in live],lambda a,b:any(sep(A,i,j)<=2*r for i in a for j in b))
            tags=[seeds&set.union(*(supp[i] for i in g)) for g in groups]
            assert min(map(len,groups))>=m
            while t<2*M:
                clusters=join([c if valid(c) else c|set.union(*(adj[v] for v in c)) for c in clusters],
                              lambda a,b:bool(a&b))
                t+=1
                if any(old<c for old in archived for c in clusters):
                    reused=True
                for c in clusters:
                    active=c&set().union(*tags)
                    if active:
                        assert all(min(A[v][q] for q in active)<=t for v in c)
                    else:
                        assert valid(c) and diameter(A,c)==0
                assert all(sum(bool(c&g) for g in tags)<=1 for c in clusters)
            for g,z in zip(groups,tags):
                if len(g)<=M:
                    cs=[c for c in clusters if c&z]
                    assert all(valid(c) for c in cs)
                    assert sum(diameter(A,c) for c in cs)<=(4 if not k else 8*M)
                    archived.extend(cs)
                    live-=g
            if live:
                new=distance(archived)
                assert all(sep(A,i,j)<=2*sep(new,i,j) for i,j in product(live,repeat=2))
                assert all(A[i][j]<=2*new[i][j]+8*M for i,j in product(range(n),repeat=2))
                A=new
        assert not live and all(valid(c) for c in clusters)
    if path:
        assert reused
        print('targeted path cases',len(cases),'reabsorption observed',reused)
    else:
        print('small UF configurations',len(cases))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions must be enabled')
    constant()
    for d in (3,5,7,9):
        circuit(d)
    stress()
    stress(True)
    print('finite checks passed')
