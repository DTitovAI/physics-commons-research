"""Account for every nontrivial equality in allroots.txt. NumPy int64 only."""
from itertools import combinations, permutations
from pathlib import Path
import numpy as np
import json

def unpack(number,n):
    g=[0]*n
    for i in range(n-1,0,-1):
        for j in range(i):
            if number>>j&1:g[i]|=1<<j;g[j]|=1<<i
        number>>=i
    assert number==0
    return g

def rank(rows):
    pivots={}
    for r in rows:
        while r:
            j=r.bit_length()
            if j not in pivots:
                pivots[j]=r
                break
            r^=pivots[j]
    return len(pivots)
def cut(g,side):
    mask=sum(1<<i for i in side)
    return rank([g[i]&~mask for i in side])
def layer(g,side):
    others=sum(1<<i for i in range(len(g)) if i not in side)
    h=[0]*(len(side)+1)
    for i,u in enumerate(side):
        for j,v in enumerate(side):
            if (g[u]>>v)&1:h[i]|=1<<j
        if g[u]&others:
            h[-1]|=1<<i;h[i]|=1<<len(side)
    return h
def count(g,root):
    n=len(g)-1;size=1<<n
    idx=[j for j in range(n+1) if j!=root]
    pop=np.array([(-1)**x.bit_count() for x in range(size)],dtype=np.int64)
    c=np.arange(size)
    a=np.zeros((size,size,4,2),dtype=np.int64)
    for u in range(2*size):
        s=sum(1<<j for j in range(n+1) if u>>j&1)
        z=sum(((g[j]&s).bit_count()%2)<<j for j in range(n+1))
        edges=sum((g[j]&s).bit_count() for j in range(n+1) if s>>j&1)//2
        minus=edges+(s&z).bit_count()//2
        y=sum(((s&z)>>j&1)<<i for i,j in enumerate(idx))
        row=sum((s>>j&1)<<i for i,j in enumerate(idx))
        free=n-((s|z)&~(1<<root)).bit_count()
        slot=((s>>root)&1)+2*((z>>root)&1)
        a[row,:,slot,free%2]+=(-1)**minus*7**(free//2)*pop[c&y]
    for j in range(n):
        b=a.reshape(-1,2,1<<j,size,4,2)
        x=b[:,0].copy();y=b[:,1].copy()
        b[:,0]=x+y;b[:,1]=x-y
    D=a[:,:,0:1,:]
    X=a[:,:,1:,::-1]*np.array([7,1],np.int64)
    is_corner=np.all(np.all(X==D,axis=-1)|np.all(X==-D,axis=-1),axis=-1)
    return int(is_corner.sum())

if __name__=='__main__':
    assert __debug__
    results=[]
    for line in Path(__file__).with_name('allroots.txt').read_text().splitlines():
        r=dict(p.split('=') for p in line.split())
        n=int(r['n'])
        if n not in (5,9):continue
        code=int(r['arg'].split(',')[0])
        g=unpack(code,n+1)
        num=[count(g,j) for j in range(n+1)]
        assert num==[4]*(n+1)
        assert sum(num)//4==int(r['equal_poly'])==int(r['equal_twirl'])
        if n==9:
            side=next(s for s in combinations(range(10),5) if cut(g,s)==1)
            layers=[layer(g,side),layer(g,[j for j in range(10) if j not in side])]
        else:side=None;layers=[g]
        assert all(cut(h,s)==3 for h in layers for s in combinations(range(6),3))
        wheel=unpack(10879,6)
        relabel=[next(p for p in permutations(range(6)) if all(
            sum(1<<p[j] for j in range(6) if h[i]>>j&1)==wheel[p[i]] for i in range(6))) for h in layers]
        results.append(dict(inputs=n,graph=code,corners_per_root_after_Z_fix=num,
                       balanced_rank_one_cut=side,layer_adjacency_bitmasks=layers,
                       relabel_to_wheel=relabel,full_rank_triples=20*len(layers)))
    print(json.dumps(results,indent=2))
