"""Coefficient certificate for PC-90514. All arithmetic is integral."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product

marks=tuple(range(4))
edges=tuple(combinations(marks,2))
orders=list(permutations(marks))

def forest(n,es):
    blocks=list(range(n))
    for i,j in es:
        a,b=blocks[i],blocks[j]
        if a==b:return None
        blocks=[b if v==a else v for v in blocks]
    return tuple(blocks[:4].index(a) for a in blocks[:4])

def rep(p):
    return [(j,i) for j,i in enumerate(p) if i!=j]
def rank(p):
    return 4-len(set(p))
def score(x,y):
    if x and y and x[0]==x[1] and y[0]!=y[1]:
        return int(x[2]==x[3])-int(y[2]==y[3])
    return 0
def split(n,es):
    for mask in range(1<<len(es)):
        a,b=[],[]
        for i,e in enumerate(es):
            (a if (mask>>i)&1 else b).append(e)
        p=forest(n,a)
        if p:
            q=forest(n,b)
            if q:yield p,q

P=sorted({forest(4,E) for n in range(4) for E in combinations(edges,n)}-{None})
assert len(P)==15
Q=[(p,q) for p in P for q in P if 1<=rank(p)+rank(q)<=3]
assert len(Q)==148

def perm(p,t):
    u=[t[p[t.index(i)]] for i in marks]
    return tuple(u.index(z) for z in u)

# Product in each color is join with a cycle test.
join={(p,r):forest(4,rep(p)+rep(r)) for p in P for r in P}
def signed(i,j):
    p,q=i
    r,s=j
    return score(join[p,r],join[q,s])
mat=[[(k,z) for k,v in enumerate(Q) if (z:=signed(u,v))] for u in Q]

def vector(n,E):
    c=Counter(split(n,E))
    return tuple(c[x] for x in Q)
def action(x):
    y=[0]*len(Q)
    for a,row in zip(x,mat):
        if a:
            for j,v in row:y[j]+=a*v
    return y

def skeletons(s):
    # Connected simple graphs, modulo internal permutations.
    points=range(s)
    pairs=list(combinations(points,2))
    seen=set()
    for m in range(s-1,len(pairs)+1):
        for A in combinations(pairs,m):
            reach={0}
            for _ in points:
                for i,j in A:
                    if i in reach or j in reach:reach.update((i,j))
            if len(reach)!=s or A in seen:continue
            for t in permutations(points):
                seen.add(tuple(sorted(tuple(sorted((t[i],t[j]))) for i,j in A)))
            yield A

def normalize(leaves,maps):
    return min(tuple(m[v] for v in leaves) for m in maps)
def representatives(s):
    points=range(s)
    maps=[{v:tuple(sorted(t[i] for i in v))
           for n in range(5) for v in combinations(marks,n)} for t in orders]
    for A in skeletons(s):
        # For each interior vertex take a subset of the four terminals.
        deg=[sum(i in e for e in A) for i in points]
        for sizes in product(*(range(3-x,5) for x in deg)):
            if not 2<=sum(sizes)<=2*s+2-len(A):continue
            for leaves in product(*(combinations(marks,d) for d in sizes)):
                if normalize(leaves,maps)!=leaves:continue
                yield [(i+4,j+4) for i,j in A]+[(i+4,j) for i in points for j in leaves[i]]

def library():
    loc={x:i for i,x in enumerate(Q)}
    T=[[loc[perm(p,t),perm(q,t)] for p,q in Q] for t in orders]
    vectors={vector(4,[e]) for e in edges}
    for s in range(1,5):
        count=0
        for E in representatives(s):
            assert len(E)<=2*s+2
            x=vector(s+4,E)
            for p in T:vectors.add(tuple(x[j] for j in p))
            count+=1
        print('size',s,'skeletons',len(list(skeletons(s))),'representatives',count,
              'distinct cumulative vectors including direct edges',len(vectors),flush=True)
    return sorted(vectors)

def triple_row(e,f):
    # Both direct edges are labeled even if parallel.
    c=Counter(split(4,[e,f]))
    return [sum(a*signed(i,j) for j,a in c.items()) if rank(i[0])+rank(i[1])==2 else 0 for i in Q]

def packed(vectors):
    # Column j encodes the jth entries of all right vectors in base 2^24.
    maxmass=max(map(sum,vectors))
    assert maxmass<=1024
    columns=[int.from_bytes(b''.join(a.to_bytes(3,'little') for a in col),'little') for col in zip(*vectors)]
    mask=int.from_bytes(bytes([0,0,32])*len(vectors),'little')
    ones=mask>>21
    def test(row):
        assert max(map(abs,row))<=1024
        z=mask+sum(a*b for a,b in zip(row,columns) if a)
        # Each signed answer is at most 2^20 in magnitude.
        # Bias 2^21 prevents borrowing and bit 21 detects its sign.
        assert z&mask==mask
        return bin((z-ones)&mask).count('1')
    positive=sum(test(action(v)) for v in vectors)
    print('strictly positive ordered pairs',positive)
    assert positive==28879379
    print('ordered truncated pairs',len(vectors)**2,'max mass',maxmass)
    for e,f in combinations_with_replacement(edges,2):test(triple_row(e,f))
    print('rank two with two direct edges',21*len(vectors))
    for k in (3,4):
        a=[sum(score(*pq) for pq in split(4,E)) for E in combinations_with_replacement(edges,k)]
        assert min(a)>=0
        print('direct edges',k,'tests',len(a),'range',min(a),max(a))

def control():
    # Keeping just rank 2 on each side gives a false negative.
    e=[(4,j) for j in (0,1,2)]
    f=[(5,j) for j in (0,2,3)]
    a=vector(6,e)
    b=vector(6,f)
    restricted=sum(v*y for v,y,(p,q) in zip(action([x if rank(i)+rank(j)==2 else 0
        for x,(i,j) in zip(a,Q)]),b,Q) if rank(p)+rank(q)==2)
    direct=sum(score(*t) for t in split(6,e+f))
    assert restricted==-1 and direct==sum(x*y for x,y in zip(action(a),b))==1
    print('rank-2-only control',restricted,'full coefficient',direct)
    # A cyclic component and a disjoint trivalent tree. Compare direct coloring
    # with multiplication of the two complete terminal signatures.
    c=[(4,5),(5,6),(4,6),(4,0),(5,1),(6,2),(6,3)]
    d=[(7,0),(7,1),(7,3)]
    left=Counter(split(8,c))
    right=Counter(split(8,d))
    z=sum(x*y*signed(i,j) for i,x in left.items() for j,y in right.items())
    assert z==sum(score(*t) for t in split(8,c+d))
    print('cyclic component control',z)

if __name__=='__main__':
    assert __debug__
    control()
    packed(library())
