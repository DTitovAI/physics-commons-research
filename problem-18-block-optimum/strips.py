"""Exact interface tests for periodic strips. Python >= 3.10, no external libraries.
All exclusions use integers. See proof.md for the role of the three enumerations.
"""
if not __debug__:
    raise SystemExit("Run with assertions enabled")
from itertools import product
from functools import lru_cache
from math import isqrt,prod
from collections import Counter
P,Q,D=111,139,250
S=10**6
@lru_cache(None)
def meas(n):
    w=[P**i.bit_count()*Q**(n-i.bit_count()) for i in range(1<<n)]
    return w

def build(a,b,edges):
    # Given an input mask on a sites, which of b sites can it reach?
    mask=[0]*a
    for i,j in edges:mask[i]|=1<<j
    allowed=[(1<<b)-1]
    for z in mask:allowed.extend([i&~z for i in allowed])
    return (allowed,meas(b))


def apply(op,v):
    # Subset zeta transform of weighted values on the layer being summed out.
    allow,w=op
    y=[i*j for i,j in zip(v,w)]
    h=1
    while h<len(y):
        for i in range(h,len(y),2*h):
            for r in range(i,i+h):y[r]+=y[r-h]
        h*=2
    return [y[-1]-y[m] for m in allow]

def norm(es,turns):
    # Discard isolated vertices. The probability-space kernel is unchanged by replication.
    A={v:j for j,v in enumerate(sorted({x for x,y in es}))}
    B={v:j for j,v in enumerate(sorted({y for x,y in es}))}
    if not es:return 0
    if len(A)>len(B):return norm([(y,x) for x,y in es],turns)
    a,b=len(A),len(B)
    F=build(a,b,[(A[x],B[y]) for x,y in es])
    G=build(b,a,[(B[y],A[x]) for x,y in es])
    f=[0]+[1]*((1<<a)-1)
    for _ in range(turns):
        new=apply(F,apply(G,f))
        g,f=f,new
    return 1+isqrt(max(x*S*S//(y*D**(a+b)) for x,y in zip(f[1:],g[1:])))

def horizontal():
    # Ladder with king adjacency. Delete empty common heights to upper-bound the norm.
    T=[0]*11
    def walk(A,B,j):
        n=len(A)+len(B)
        if n>10:return
        if A and B:
            e=[(x,y) for x in A for y in B if abs(x-y)<=1]
            if len({x for x,y in e})==len(A) and len({y for x,y in e})==len(B):
                T[n]=max(T[n],norm(e,3))
        if n==10:return
        walk(A+[j],B,j+1)
        if A:walk(A,B+[j],j+1)
        if n<=8:walk(A+[j],B+[j],j+1)
    walk([],[],0)
    for i in range(1,len(T)):T[i]=max(T[i],T[i-1])
    return T

def zig(limit=14):
    # A component has an alternating spine of inner sites and optional leaves on the opposite side.
    # A single isolated edge is allowed. Undirected spine reversal does not exchange the layers.
    bysize={}
    def rec(c,start,l):
        k=len(c);n=k+l
        if k and n>=2 and (start,c)<=(start^((k-1)%2),c[::-1]):
            E=[]
            for i,b in enumerate(c):
                a=i+1
                for w in ([a+1] if a<k else [])+([-a] if b else []):
                    E.append((a,w) if (start+i)%2==0 else (w,a))
            bysize.setdefault(n,[]).append(tuple(E))
        if n<limit:rec(c+(0,),start,l)
        if n+2<=limit:rec(c+(1,),start,l+1)
    rec((),0,0);rec((),1,0)
    pool=sorted((n,es) for n,G in bysize.items() for es in set(G))
    H={};count=0
    def extend(j,n,E):
        nonlocal count
        if n:
            count+=1
            h=n,len(E)
            H[h]=max(H.get(h,0),norm(E,3))
        for t in range(j,len(pool)):
            u,part=pool[t]
            if n+u>limit:break
            extend(t,n+u,E+[(x+32*n,y+32*n) for x,y in part])
    extend(0,0,[])
    return H,count

def edge_budget(H,steps,sites):
    # Sum of endpoints counted with multiplicity is at most 2*sites.
    V={(0,0):1}
    for i in range(steps):
        W={}
        for (n,e),m in V.items():
            for (r,f),u in H.items():
                if n+r<=2*sites:
                    key=(n+r,e+f)
                    W[key]=max(W.get(key,0),m*u)
        V=W
    r=next((x for x in sorted({e for n,e in V}) if max(z for (n,e),z in V.items() if e==x)*D**(2 if steps==5 else 1)>=S**steps*Q**(2 if steps==5 else 1)),None)
    return r

def axial(g,T):
    d,e=g
    W=[[] for i in range(d)]
    for x,y in T:
        q,r=divmod(x,d); W[r].append(y-q*e)
    return [sorted(t) for t in W]

def stepseq(A,B):
    # 0 is closed, 1 is marked, larger labels other components
    E=[]
    for j,y in enumerate(B):
        E.append([i for i,z in enumerate(A) if abs(z-y)<=1])
    new=[]
    for mask in range(1,1<<len(B)):
        w=P**mask.bit_count()*Q**(len(B)-mask.bit_count())
        new.append((w,[(E[j],j>0 and B[j-1]==y-1 and bool(mask>>(j-1)&1)) if mask>>j&1 else None for j,y in enumerate(B)]))
    return new

def row(t,steps):
    # All sites with a common label connect in the past, including the source (1).
    counts=Counter()
    for w,B in steps:
        prev=list(t)
        out=[]
        k=max(t)+1
        for v in B:
            if v is None:out.append(0);continue
            ids,touch=v
            vals={prev[j] for j in ids}-{0}
            if touch:vals.add(out[-1])
            if not vals:out.append(k);k+=1;continue
            r=min(vals)
            if len(vals)>1:
                prev=[r if x in vals else x for x in prev]
                out=[r if x in vals else x for x in out]
            out.append(r)
        if 1 not in out:continue
        lab={0:0,1:1}
        counts[tuple(lab.setdefault(z,len(lab)) for z in out)]+=w
    return list(counts.items())

def diag(d,c):
    return [(i,i-j) for j,k in enumerate(c) for i in range(d) if k>>i&1]

def oblique(c):
    return [(s*2%3,(2*(s*2%3)-s)//3) for s in c]



def occupancy(W):
    return prod(D**len(a)-Q**len(a) for a in W)*D >= Q*D**sum(map(len,W))


def check_widths(H):
    for d,N in [(2,5),(3,10),(4,16),(5,16)]:
        # For d>=5 it suffices to check the first five consecutive columns.
        worst=count=0
        for w in product(range(1,N-d+2),repeat=d):
            if sum(w)>N or not occupancy([range(i) for i in w]):continue
            assert d<5
            count+=1
            t=prod(H[x+y] for x,y in zip(w,w[1:]+w[:1]))
            assert D*t<Q*S**d
            worst=max(worst,t)
        print('axial:',d,N,count,'max product numerator',worst,'over',S**d)
    z=norm([(0,0),(1,1)],4)
    assert z*D<S*Q
    print('parallel matching',z,'over',S)


def diagonals(d,n,goal):
    """Nonempty and singly empty levels in z=x-y. x mod d is the bit index."""
    pc=int.bit_count
    def rotate(t):return t*2%(1<<d) + (t>>(d-1))
    @lru_cache(None)
    def steps(t,k):
        return [(v,k-pc(v),2*pc(v&rotate(v))+pc(t&v)+pc(rotate(t)&v))
                for v in range(int(t==0),1<<d) if pc(v)<=k]
    @lru_cache(None)
    def best(t,k):
        if not k:return 0
        return max(h+best(v,r) for v,r,h in steps(t,k))
    def walk(c,t,k,g):
        if g>best(t,k):return
        if not k:
            yield diag(d,c)
            return
        for v,r,h in steps(t,k):yield from walk(c+(v,),v,r,g-h)
    yield from walk((),0,n,goal)


def slants(n,goal):
    """Level s=2x-3y. t marks the last three occupied/empty positions."""
    def steps(t):
        for i in range(1,6):
            v=t<<i
            yield i,(v&7)|1,(v&2)+((v>>2)&1)+((v>>3)&1)
    @lru_cache(None)
    def best(t,k):
        if not k:return 0
        return max(h+best(v,k-1) for i,v,h in steps(t))
    def walk(c,t,k,g):
        if g>best(t,k):return
        if not k:
            yield oblique(c)
            return
        for i,v,h in steps(t):yield from walk(c+(c[-1]+i,),v,k-1,g-h)
    yield from walk((0,),1,n-1,goal)

@lru_cache(None)
def cross(A,B):
    return norm([(i,j) for i in A for j in B if abs(i-j)<=1],2)

def cut_norm(a,b):
    h=a[0]
    return cross(tuple(i-h for i in a),tuple(j-h for j in b))

# Both starting parities of the diagonal layering must work.
@lru_cache(None)
def znorm(E):
    return norm(E,3)

def zbound(g,T,c):
    d=sum(g)
    m=1 if d%2==0 else 2
    W=[[] for _ in range(d*m//2)]
    for x,y in T:
        for _ in range(m):
            j,h=divmod(x+y+c,d*m)
            W[h//2].append((x-m*g[0]*j,y-m*g[1]*j))
            x+=g[0];y+=g[1]
    L=[sorted(v) for v in W]+[sorted((x+m*g[0],y+m*g[1]) for x,y in W[0])]
    def links(A,B):
        return tuple((i,j) for i,(x,y) in enumerate(A) for j,(v,w) in enumerate(B)
                     if max(abs(x-v),abs(y-w))==1)
    return prod(znorm(links(a,b)) for a,b in zip(L,L[1:]))*D**m >= S**len(W)*Q**m


def check_strips(g,shapes):
    counts=Counter()
    for T in shapes:
        counts['strips']+=1
        W=axial(g,T)
        assert len(set(T))==len(T) and all(len(w)==len(set(w)) for w in W)
        if not occupancy(W):continue
        counts['occupied']+=1
        L=W+[[v+g[1] for v in W[0]]]
        if prod(cut_norm(a,b) for a,b in zip(L,L[1:]))*D<S**g[0]*Q:continue
        counts['interface']+=1
        if not zbound(g,T,0) or not zbound(g,T,1):continue
        counts['both diagonals']+=1
        r=connected(L,len(T))
        counts['steps:'+str(r)]+=1
    assert counts['strips']=={(2,2):8,(3,3):2952,(3,2):4878}[g]
    print('strip',g,dict(counts),flush=True)


def connected(L,n):
    # The first column is completely wired. Each full period adds n new sites.
    steps=[stepseq(a,b) for a,b in zip(L,L[1:])]
    cache=[{} for _ in steps]
    w={(1,)*len(L[0]):1}
    for r in range(1,101):
        for c,z in zip(cache,steps):
            v=Counter()
            for t,p in w.items():
                if t not in c:c[t]=row(t,z)
                for a,wt in c[t]:v[a]+=p*wt
            w=v
        if sum(w.values())<Q**r*D**((n-1)*r):return r
    raise AssertionError(L)

if __name__=='__main__':
    A=horizontal()
    print('axial table',A)
    check_widths(A)
    H,n=zig()
    print('diagonal graphs',n,flush=True)
    for steps,sites in ((2,8),(3,16),(5,26)):
        b=edge_budget(H,steps,sites)
        print('budget',steps,sites,b,flush=True)
        assert b=={2:12,3:24,5:33}[steps]
        if steps==5:check_strips((3,2),slants(13,b))
        else:check_strips((steps,steps),diagonals(steps,sites,2*b))
