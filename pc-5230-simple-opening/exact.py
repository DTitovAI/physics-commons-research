"""Integer gap moments and finite-field squarefreeness diagnostics for the open parent."""
from itertools import combinations
from math import comb
from check import moves,melt,base,apply,occ

def comps(h,j):
    if j==0:
        yield (h,)
    else:
        for a in range(h+1):
            for v in comps(h-a,j-1):
                yield (a,)+v

def marks(k,H):
    c=list(comps(H,k))
    index={v:i for i,v in enumerate(c)}
    edges=[]
    for v in c:
        row=[]
        for a in range(k+1):
            if v[a]==0:
                continue
            for b in (a-1,a+1):
                if 0<=b<=k:
                    y=list(v)
                    y[a]-=1
                    y[b]+=1
                    row.append(index[tuple(y)])
        edges.append(row)
    m=k//2
    moments=[[0]*(k+1) for r in range(m+1)]
    for i,v in enumerate(c):
        walk={i:1}
        for step in range(2*m+1):
            if step%2==0:
                for j,h in enumerate(v):
                    if h:
                        moments[step//2][j]+=walk.get(i,0)
            nxt={}
            for a,f in walk.items():
                for b in edges[a]:
                    nxt[b]=nxt.get(b,0)+f
            walk=nxt
    for r,row in enumerate(moments):
        assert row==row[::-1]
        assert len(set(row[r:k+1-r]))==1
        if r:
            assert row[r-1]<row[r]
            if H==1:
                assert row[r]-row[r-1]==1
    assert moments[0][0]*(k+H)==len(c)*H
    return len(c)

# A finite specialization is only a test of nonvanishing of a discriminant.
# The actual parameters in the proof are common to all sizes.
p=1000000009
iunit=next(t for x in range(2,100) for t in [pow(x,(p-1)//4,p)] if t*t%p==p-1)
def parent(L):
    N=(L-1)//2
    basis=[''.join('1' if j in S else '0' for j in range(L))
           for S in combinations(range(L),N)]
    idx={w:j for j,w in enumerate(basis)}
    columns=[]
    for j,w in enumerate(basis):
        z='000'+w+'000'
        a=occ(z,'1101')
        diag=(20*(occ(z,'11')+occ(z,'100'))+17*(a+occ(z,'0010'))
              +19*a+23*occ(z,'1011'))
        col={j:diag}
        for u,v,r,s in moves+[(u,v,0,1) for u,v in base]+[(u,v,3,1) for u,v in melt]:
            re,im=[(1,0),(3,5),(7,11),(13,0)][r]
            for x,y,c in [(u,v,re+im*iunit),(v,u,re-im*iunit)]:
                for target in apply(w,x,y):
                    k=idx[target]
                    col[k]=(col.get(k,0)+s*c)%p
        columns.append(list(col.items()))
    return columns

def recurrence(seq):
    # Berlekamp-Massey over the prime field, returned in ascending powers.
    C=[1]+[0]*len(seq)
    B=C[:]
    deg=0
    jump=1
    prev=1
    for n,y in enumerate(seq):
        gap=(y+sum(C[i]*seq[n-i] for i in range(1,deg+1)))%p
        if gap==0:
            jump+=1
            continue
        saved=C[:]
        factor=gap*pow(prev,-1,p)%p
        for i in range(len(C)-jump):
            C[i+jump]=(C[i+jump]-factor*B[i])%p
        if deg*2<=n:
            deg=n+1-deg
            B=saved
            prev=gap
            jump=1
        else:
            jump+=1
    return C[:deg+1][::-1]

def trim(v):
    while v and not v[-1]:
        v.pop()
    return v

def squarefree(f):
    a=f[:]
    b=trim([i*f[i]%p for i in range(1,len(f))])
    while b:
        inv=pow(b[-1],-1,p)
        while len(a)>=len(b):
            c=a[-1]*inv%p
            offset=len(a)-len(b)
            for j,t in enumerate(b):
                a[j+offset]=(a[j+offset]-c*t)%p
            trim(a)
        a,b=b,a
    return len(a)==1

def test(L):
    A=parent(L)
    d=len(A)
    assert d==comb(L,(L-1)//2)
    vector=[pow(13,j,p) for j in range(d)]
    dual=[pow(31,j,p) for j in range(d)]
    scalar=[]
    for _ in range(2*d):
        scalar.append(sum(x*y for x,y in zip(vector,dual))%p)
        new=[0]*d
        for value,col in zip(vector,A):
            for i,t in col:
                new[i]+=value*t
        vector=[x%p for x in new]
    f=recurrence(scalar)
    assert len(f)==d+1 and f[-1]==1,(L,d,len(f)-1)
    assert all(sum(x*y for x,y in zip(f,scalar[j:j+d+1]))%p==0 for j in range(d))
    assert squarefree(f)
    return d

if __name__=='__main__':
    print('gap traces, k=1..7 and H=1..4, total basis sizes',
          sum(marks(k,h) for k in range(1,8) for h in range(1,5)))
    print('prime',p,'square root of -1',iunit)
    for L in range(7,13):
        print('open L',L,'full recurrence degree',test(L),'square-free')

