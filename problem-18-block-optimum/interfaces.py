"""Second calculation of the interface cutoffs. Python >= 3.10. No imports from the first calculation.
Build the Gram kernel by inclusion-exclusion on neighbour sets. Enumerate colored trees
up to isomorphism and use unordered multisets for disjoint unions.
"""
from functools import lru_cache
from itertools import product, combinations
from math import prod, isqrt
from collections import Counter
if not __debug__:
    raise SystemExit("Run with assertions enabled")
D, P, Q, S = 250,111,139,10**6

@lru_cache(None)
def bound(neighbours):
    # A tuple of bit sets on the far side, one set per vertex on the near side.
    a=len(neighbours)
    masks=[0]
    for m in neighbours:masks += [x|m for x in masks]
    b=masks[-1].bit_count()
    assert b>=a and all(neighbours)
    no_edge=[Q**i*D**(b-i) for i in range(b+1)]
    w=[P**j.bit_count()*Q**(a-j.bit_count()) for j in range(1,len(masks))]
    lump=Counter()
    for m,v in zip(masks[1:],w):lump[m]+=v
    # The probability that both near-side masks see the same random far-side layer
    # with at least one open neighbour each. Identical neighbourhoods give identical rows.
    z={m:no_edge[m.bit_count()] for m in lump}
    gram=[[D**b-z[m]-z[n]+no_edge[(m|n).bit_count()] for n in lump] for m in lump]
    v=[1]*len(lump)
    for _ in range(3):
        prev=v
        scaled=[x*y for x,y in zip(prev,lump.values())]
        v=[sum(x*y for x,y in zip(row,scaled)) for row in gram]
    # Smallest integer not below a million times the upper bound.
    def round_up(n,d):
        return 1+isqrt((n*S*S-1)//(d*D**(a+b)))
    return max(round_up(m,n) for m,n in zip(v,prev))

def evaluate(edges):
    left=sorted({x for x,y in edges})
    right=sorted({y for x,y in edges})
    if len(left)>len(right):return evaluate([(y,x) for x,y in edges])
    cols={y:1<<j for j,y in enumerate(right)}
    rows=Counter()
    for x,y in edges:rows[x]|=cols[y]
    return bound(tuple(sorted(rows.values())))

def axial():
    # List every pair of nonempty subsets of the same interval, with no common hole.
    H=[0]*11
    for h in range(1,11):
        for word in product((1,2,3),repeat=h):
            n=h+word.count(3)
            if n>10 or n<2:continue
            e=[(i,j) for i,x in enumerate(word) if x&1 for j in range(max(0,i-1),min(h,i+2)) if word[j]&2]
            if e:H[n]=max(H[n],evaluate(e))
    for i in range(2,11):H[i]=max(H[i],H[i-1])
    print("Axial upper numerators",H[2:],flush=True)
    for period,total in [(2,5),(3,10),(4,16),(5,16)]:
        good=0
        for t in range(period,total+1):
            for breaks in combinations(range(1,t),period-1):
                W=tuple(b-a for a,b in zip((0,)+breaks,breaks+(t,)))
                if prod(D**k-Q**k for k in W)*D<Q*D**t:continue
                good+=1
                assert prod(H[n+m] for n,m in zip(W,W[1:]+W[:1]))*D < Q*S**period
        print('Period',period,'surviving occupancy',good,flush=True)
        if period==5:assert good==0
    assert evaluate([(0,0),(1,1)])*D<Q*S

def components():
    # A tree is identified by the lexicographically least colored rooted encoding.
    shapes={}
    for k in range(1,15):
        for count in range(max(0,2-k),min(k,14-k)+1):
            for leaves in combinations(range(k),count):
                edges=[(i-1,i) for i in range(1,k)]+[(x,k+i) for i,x in enumerate(leaves)]
                adj=[[] for i in range(k+count)]
                for x,y in edges:adj[x].append(y);adj[y].append(x)
                for start in (0,1):
                    colors=[(i+start)%2 for i in range(k)]+[(x+start+1)%2 for x in leaves]
                    def mark(i,parent):
                        return (colors[i],tuple(sorted(mark(j,i) for j in adj[i] if j!=parent)))
                    key=min(mark(i,-1) for i in range(k+count))
                    shapes[key]=(k+count,[(u,v) if colors[u]==0 else (v,u) for u,v in edges])
    return sorted(shapes.values())

def score(H,k,n,b):
    # With fewer than the required number of edges, even the largest product fails.
    dp={(0,0):1}
    for _ in range(k):
        nxt=Counter()
        for (v,e),x in dp.items():
            for (w,j),y in H.items():
                if v+w<=2*n:nxt[v+w,e+j]=max(nxt[v+w,e+j],x*y)
        dp=nxt
    return min(e for (v,e),x in dp.items() if D**b*x>=Q**b*S**k)

def diagonal():
    pool=components()
    H=Counter()
    def walk(i,v,es):
        if es:H[v,len(es)]=max(H[v,len(es)],evaluate(es))
        for j in range(i,len(pool)):
            count,part=pool[j]
            if count+v>14:break
            walk(j,v+count,es+[(x+v,y+v) for x,y in part])
    walk(0,0,[])
    print('Component types',len(pool),'occupied bins',len(H),flush=True)
    z=[score(H,*a) for a in [(2,8,1),(3,16,1),(5,26,2)]]
    print('Necessary interface edge counts',z,flush=True)
    assert all(i>=j for i,j in zip(z,(12,24,33)))

if __name__=='__main__':
    axial()
    diagonal()
