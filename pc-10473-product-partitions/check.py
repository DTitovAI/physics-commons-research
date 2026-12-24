"""Exact integer tests. Each displayed nonzero factor is to be normalized separately."""
from itertools import combinations, product
from collections import defaultdict, Counter
if not __debug__:
    raise SystemExit("Use ordinary Python without -O")

def dot(x,y):
    assert len(x)==len(y)
    return sum(a*b for a,b in zip(x,y))

def ray(x):
    x=tuple(x)
    first=next(t for t in x if t!=0)
    return x if first>0 else tuple(-v for v in x)

def axes(n):
    return [tuple(int(j==i) for j in range(n)) for i in range(n)]

def add(x,y,t=1):
    return tuple(a+t*b for a,b in zip(x,y))

def contexts4():
    e=axes(4)
    for i,j,k in [(1,2,3),(2,3,1),(3,1,2)]:
        yield [e[j], e[k], add(e[0],e[i]), add(e[0],e[i],-1)]
        for s in [1,-1]:
            z=add(e[0],e[i],-s)
            yield [add(e[0],e[i],s),add(e[j],e[k]),
                   add(add(z,e[j]),e[k],-1),add(add(z,e[k]),e[j],-1)]

def cross(x,y):
    return tuple(x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3] for i in range(3))

def contexts3():
    e=axes(3)
    yield e
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        yield [e[k],add(e[i],e[j]),add(e[i],e[j],-1)]
    for a,b in product([1,-1],repeat=2):
        h=(1,a,b)
        for i,j in [(0,1),(1,2),(2,0)]:
            g=add(e[i],e[j],-h[i]*h[j])
            yield [h,g,ray(cross(h,g))]

def orthogonal(rows,n):
    assert len(rows)==n
    assert all(len(u)==n and dot(u,u)>0 for u in rows)
    assert all(dot(u,v)==0 for u,v in combinations(rows,2))

def lift(C):
    m,n=len(C),len(C[0])
    slots=defaultdict(list)
    for i,B in enumerate(C):
        orthogonal(B,n)
        for u in B:
            slots[ray(u)].append(i)
    assert all(len(set(x)&set(y))<=1 for x,y in combinations(slots.values(),2))
    blocks={1:[[1]],2:[[1,1],[1,-1]],3:[[-1,2,2],[2,-1,2],[2,2,-1]]}
    pairs=[]
    for v,rows in slots.items():
        M=blocks[len(rows)]
        orthogonal(M,len(rows))
        for col in M:
            assert all(col)
            x=[0]*m
            for i,t in zip(rows,col):
                x[i]=t
            pairs.append((tuple(x),v))
    return pairs,Counter(map(len,slots.values()))

def check_opb(pairs,m,n):
    assert len(pairs)==m*n
    assert all(len(a)==m and len(b)==n and dot(a,a)*dot(b,b)>0 for a,b in pairs)
    assert all(dot(a,x)*dot(b,y)==0 for (a,b),(x,y) in combinations(pairs,2))

def max_orth(rows):
    # Exhaust all cliques by branching on the first remaining index.
    nbr=[{i for i in range(j+1,len(rows)) if dot(u,rows[i])==0}
         for j,u in enumerate(rows)]
    def visit(cand,cur,best):
        while len(cur)+len(cand)>len(best):
            j=min(cand)
            cand.remove(j)
            nxt=cur+[j]
            if len(nxt)>len(best):
                best=nxt
            best=visit(cand & nbr[j],nxt,best)
        return best
    return visit(set(range(len(rows))),[],[])

C=list(contexts4())
P,hist=lift(C)
assert hist=={2:18}
check_opb(P,9,4)
best=max_orth([x for x,v in P])
assert len(best)==8
print("9 x 4: all 630 off-diagonal tests passed. Exact maximum on first list",len(best))
# With no change of basis on occurrences the obstruction disappears.
control=[axes(9)[i] for i in range(9) for _ in C[i]]
assert len(max_orth(control))==9
print("Unmixed control admits 9 orthogonal first factors")

Q=list(contexts3())
L,hist=lift(Q)
assert hist=={1:12,2:3,3:10}
check_opb(L,16,3)
# Fix the root triple's colours. Every assignment extends on the three
# pair triples. Count full sign rays whose three neighbours use all colours.
blocked=Counter()
for bits in product([0,1],repeat=3):
    colors={v:i for i,v in enumerate(Q[0])}
    for (e,p,m),flip in zip(Q[1:4],bits):
        i,j=sorted(set(range(3))-{colors[e]})
        colors[p],colors[m]=(i,j) if not flip else (j,i)
    seen=defaultdict(set)
    for h,g,_ in Q[4:]:
        seen[h].add(colors[g])
    assert len(seen)==4
    blocked[sum(len(s)==3 for s in seen.values())]+=1
assert blocked=={1:8}
print("16 x 3: all 1128 off-diagonal tests passed. All 8 colourings blocked")

# Simultaneously obstruct both lists with a rational Householder basis.
v=list(range(1,10))
G=[tuple(dot(v,v)*int(i==j)-2*x*y for j,y in enumerate(v)) for i,x in enumerate(v)]
orthogonal(G,9)
assert all(dot(g,a)!=0 for g in G for a,b in P)
z4,z9=(0,)*4,(0,)*9
U=[(a+z4,b+z9) for a,b in P]+[(z9+b,z4+a) for a,b in P]
U+=[(a+z4,z4+b) for a,b in product(G,G)]
U+=[(z9+a,b+z9) for a,b in product(axes(4),axes(4))]
check_opb(U,13,13)
print("13 x 13: all 14196 off-diagonal tests and both cross-block tests passed")
