"""Exact checks of the orbit implication, interval assignment and graph probes.

The seven non-subadditivity rows are transcribed from Table 1 of
S. Hernandez Cuenca, https://arxiv.org/abs/1903.09148 .
A repeated word encodes a coefficient. X is the sixth, purifying position.
"""
from itertools import combinations, permutations, product
from collections import Counter, defaultdict, deque

assert __debug__
F=frozenset
def sets(v,k):
    return [F(x) for x in combinations(sorted(v),k)]
def allsets(v):
    return [s for j in range(len(v)+1) for s in sets(v,j)]

V=F(range(5))
rows=[
("AB AC BC","A B C ABC"),
("ABC ADE BCDE","A BC DE ABCDE"),
("ABC ABD ACE BDE CDE","AB AC BD CE DE ABCDE"),
("ABC ABD ABE ACD ACE ADE BCE BDE CDE","AB AC AD BE CE DE BCD ABCE ABDE ACDE"),
("ABC ABC ABC ABD ABD ABD ABE ACD ACE ACE ACE ADE BCD BCE BDE CDE","AB AB AC AC AD AE BC BD BD CE CE DE ABCD ABCD ABCE ABCE ABDE ACDE"),
("ABC ABC ABD ABE ACD ADE BCE BDE","AB AC AD BC BE DE ABCD ABCE ABDE"),
("AD BC ABE ACE ADE BDE CDE","A B C D AE DE BCE ABDE ACDE")]

def data(row,perm):
    def sub(x):
        s=F(perm[ord(c)-65] for c in x)
        return F(range(6))-s if 5 in s else s
    q=Counter(map(sub,row[0].split()))
    q.subtract(map(sub,row[1].split()))
    return tuple(q[S] for S in allsets(V))

def solve5(q):
    f=Counter({K:-sum(v for J,v in zip(allsets(V),q) if K<=J)
               for K in allsets(V) if K})
    assert min(f.values())==0 and all(f[K]==0 for K in f if len(K)<3)
    d=f[V]
    u=[f[V-{i}] for i in range(5)]
    t={e:f[V-e] for e in sets(V,2)}
    A=[i for i in V if u[i]>0]
    assert sum(u)>=3*d
    for i in V:
        assert sum(u)-u[i]>=2*d
        assert sum(t[e] for e in t if i in e)>=2*u[i]
        for j in V-{i}:
            assert sum(u)-u[i]-u[j]>=d
            assert sum(t[e] for e in t if i in e and j not in e)>=u[i]
            assert u[i]+u[j]+sum(t[e] for e in t if e.isdisjoint({i,j}))>=2*d
    def doubles(left):
        if not left:return True
        for e in t:
            if not t[e] or any(not u[i] for i in e):continue
            t[e]-=1
            for i in e:u[i]-=1
            ok=doubles(left-1)
            for i in e:u[i]+=1
            t[e]+=1
            if ok:return True
        return False
    assert doubles(d)
    if d and len(A)==3:
        internal=tuple(sorted(t[e] for e in sets(A,2)))
        assert min(internal)>=d
        return d,tuple(sorted(u)),internal

for j,(row,m) in enumerate(zip(rows,[20,45,72,10,60,60,90]),2):
    orbit={data(row,p) for p in permutations(range(6))}
    assert len(orbit)==m
    tests=set(filter(None,map(solve5,orbit)))
    assert tests==({(1,(0,0,1,1,1),(1,1,1))} if j==2 else set())
    print("Orbit",j,"distinct",m,"positive top with three active indices",sorted(tests))

# Compute hinge coefficients by finite differences, independently of q.
def hinge(w,h,expected):
    for X in allsets(range(len(w))):
        x=sum((-1)**(len(X)-len(Y))*max(0,sum(w[i] for i in Y)-h)
              for Y in allsets(X))
        assert x==expected.get(X,0)
for m in range(3):
    expected={K:1 for K in sets(V,4) if F(range(m))<=K}
    expected[V]=m-3
    hinge([2]*m+[1]*(5-m),3+m,expected)
E={K:1 for K in sets(V,3) if {0,1}<=K}
E[V-{0}]=E[V-{1}]=1
E[V]=-2
hinge([2,2,1,1,1],4,E)
for m in range(2):
    X=F(range(4))
    E={K:1 for K in sets(X,3) if F(range(m))<=K}
    E[X]=m-2
    hinge([2]*m+[1]*(4-m),2+m,E)
print("All six star expansions checked by subset inversion.")

def send(demand,rights,capacity):
    # Unit augmentations on a bipartite graph. The result counts arc uses.
    start,end="start","end"
    g=defaultdict(Counter)
    for v,d in demand.items():
        g[start][v]=d
        for u in rights:
            if u<v:g[v][u]=capacity(v,u)
    for u,d in rights.items():g[u][end]=d
    for _ in range(sum(demand.values())):
        seen={start:None}
        queue=deque([start])
        while queue and end not in seen:
            x=queue.popleft()
            for y,c in g[x].items():
                if c>0 and y not in seen:
                    seen[y]=x
                    queue.append(y)
        if end not in seen:return None
        y=end
        while y!=start:
            x=seen[y]
            g[x][y]-=1
            g[y][x]+=1
            y=x
    return {(v,u):g[u][v] for v in demand for u in rights if u<v}

def intervals(f):
    # Here every five-set has exactly three positive faces.
    d={T:v for T,v in f.items() if len(T)==5 and v}
    u={T:v for T,v in f.items() if len(T)==4 and v}
    t={T:v for T,v in f.items() if len(T)==3 and v}
    assert all(sum(T<U for U in u)<=2 for T in sets(set().union(*u),3))
    adj={v:[U for U in u if U<v] for v in d}
    assert all(len(X)==3 for X in adj.values())
    sent=send({v:2*c for v,c in d.items()},u,lambda v,U:d[v])
    if sent is None:return None
    out=Counter()
    for v in d:
        for U in adj[v]:
            A,B=[x for x in adj[v] if x!=U]
            h=d[v]-sent[v,U]
            assert h>=0
            out[A&B,v]+=h
            t[A&B]-=h
            u[A]-=h
            u[B]-=h
    assert min(t.values())>=0 and min(u.values())>=0
    singles=send(u,t,lambda v,U:u[v])
    assert singles is not None
    for (v,U),q in singles.items():
        out[U,v]+=q
        t[U]-=q
    for T,q in t.items():
        assert q>=0
        out[T,T]+=q
    z=Counter()
    for (T,X),q in out.items():
        assert len(T)==3 and T<=X
        for Y in allsets(X-T):z[T|Y]+=q
    assert +z==+f
    return sum(out.values())

def grid(a,b):
    # Sum of MMI terms with main blocks {i}, {j}, entire opposite side.
    L,R=F(range(3)),F(range(3,6))
    f=Counter()
    for P,Q,k in [(L,R,a),(R,L,b)]:
        for C in sets(P,2)[:k]:
            for S in allsets(Q):
                if S:f[C|S]+=1
    return f

for i,j in [(1,1),(1,3),(2,2),(3,3)]:
    print("MMI overlap K_%d,%d, interval reconstruction, terms"%(i,j),intervals(grid(i,j)))
g=grid(3,3)
for U in g:
    if len(U)==4:g[U]=1
assert intervals(g) is None
print("Artificial K_3,3 with nine unit capacities fails demand 12 as expected. No validity claim.")

# Directly optimize a small circuit over ALL internal assignments.
# g=(x0 AND x1) OR x2, probe a. Incoming weights dominate downstream.
def gate_test(weak):
    for x,y,z,a in product(range(2),repeat=4):
        costs={}
        for u,v in product(range(2),repeat=2):
            costs[u,v]=weak*((x!=u)+(y!=u)+u)+3*((u!=v)+(z!=v)+(1-v))+(a!=v)
        best={r for r,v in costs.items() if v==min(costs.values())}
        if best!={(x*y,int(x*y or z))}:return False
    return True
assert gate_test(5) and not gate_test(1)
for i,z in product(range(2),repeat=2):
    assert int(i+z>=2)==i*z and int(i+z+1>=2)==int(i or z)
print("Majority probe forced on all inputs. Reversed weight hierarchy rejected.")
