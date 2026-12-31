"""Exact verification of the strip theorem constants and rational endpoint formula.
Optional --strip R W evaluates the finite threshold at width W on the lower grid.
The width-400 formula is finite but NOT a practical decimal computation.
"""
from fractions import Fraction as Q
from collections import defaultdict, deque
from functools import lru_cache
from itertools import product
import sys

S, T, W = 10**6, 10**4, 400
ONE=Q(1)
START=()
END='terminal'

@lru_cache(None)
def graph(j):
    """States are matchings of row stubs, with -1 and -2 for the two terminals."""
    assert j>=1
    edges={}
    todo=deque([START])
    seen={START}
    while todo:
        state=todo.popleft()
        inc={v for pair in state for v in pair}
        row=defaultdict(int)
        for left,right in product(range(1+(-1 not in inc)),range(1+(-2 not in inc))):
            for cross in range(1<<(j-1)):
                # The outgoing edge at each site is fixed by parity.
                blocks=[set(p) for p in state]
                hor=0
                upward=[]
                illegal=False
                for i in range(j):
                    h=(cross>>i)&1
                    source=left and i==0
                    sink=right and i==j-1
                    deg=(i in inc)+hor+h+source+sink
                    if deg>2:
                        illegal=True
                        break
                    out=deg%2
                    hor=h
                    if not deg:
                        continue
                    if out:upward.append(i)
                    nodes=[i]
                    if h:nodes.append(i+1)
                    if source:nodes.append(-1)
                    if sink:nodes.append(-2)
                    for v in nodes:
                        if not any(v in b for b in blocks):blocks.append({v})
                    for v in nodes[1:]:
                        p=next(b for b in blocks if i in b)
                        q=next(b for b in blocks if v in b)
                        if p is q:
                            illegal=True
                            break
                        p.update(q)
                        blocks.remove(q)
                    if illegal:break
                if illegal or not blocks:continue
                ports=set(upward)|{-1,-2}
                nxt=tuple(sorted(tuple(sorted(b & ports)) for b in blocks))
                assert all(len(p)==2 for p in nxt)
                if (-2,-1) in nxt:
                    if len(nxt)>1:continue
                    nxt=END
                if nxt!=END and nxt not in seen:
                    seen.add(nxt)
                    todo.append(nxt)
                row[(nxt,bin(cross).count("1")+left,len(upward))]+=1
        edges[state]=tuple((v,h,u,k) for (v,h,u),k in row.items())
    pred=defaultdict(set)
    for i,row in edges.items():
        for v,*_ in row:pred[v].add(i)
    live={END}
    todo.append(END)
    while todo:
        for i in pred[todo.popleft()]:
            if i not in live:
                live.add(i)
                todo.append(i)
    return {i:[e for e in row if e[0] in live] for i,row in edges.items() if i in live}

def bridge(j,a,b):
    """B_j for a step of weight a normal to seams, b parallel. None means infinity."""
    assert a>0 and b>0
    rows={}
    for u,edges in graph(j).items():
        d=defaultdict(Q)
        for v,h,k,num in edges:d[v]+=num*a**h*b**k
        rows[u]=d
    for u in list(rows):
        if u==START:continue
        d=rows.pop(u)
        loop=d.pop(u,0)
        if loop>=1:return None
        for v,r in rows.items():
            if u in r:
                f=r.pop(u)/(1-loop)
                for w,c in d.items():r[w]+=f*c
    return rows[START][END]

def predicate(m,k,w):
    z=Q(T,k)
    r=Q(m,S)
    for j in range(1,w+1):
        for a,b in ((z,z*r),(z*r,z)):
            v=bridge(j,a,b)
            if v is None or v>1:return True
    return False

def last(m,w):
    lo,hi=T,3*T
    while hi-lo>1:
        j=(lo+hi)//2
        if predicate(m,j,w):lo=j
        else:hi=j
    return lo

def small(m):
    a,b=Q(m,S),Q(m+1,S)
    return 1+2*a-2*a*a,1+4*b-10*b*b

def endpoint(m,k):
    scale=Q(10121,10000) if m<100000 else Q(10105,10000)
    return Q(k,T),Q(k+1,T)*scale*Q(m+1,m)

# Separate conditional corollary, not an input to the main argument.
def high(m):
    a,b=Q(m,S),Q(m+1,S)
    return Q('2.63332443')*(1-Q('0.507')*(1-a)),Q('2.6586513')*(1-Q(89,200)*(1-b))

def verify():
    assert (Q('2.6586513')/Q('2.338521'))**200>Q(4,3)**89
    assert 2*Q('0.507')-1>=Q('0.507')**2/20
    for m in [950000,S-1]:
        a,b=high(m)
        assert 0<b-a<Q(1,30)
    print("Conditional interpolation check, r=19/20:",*high(950000))
    # Upper edge of the cell containing 0.017.
    vmax=Q(17001,S)
    assert 2-70*vmax>0
    assert 2*vmax-8*vmax**2+Q(2,S)<Q(1,30)
    assert 17001*128>S
    for r,a,base,cell in [(Q(1,128),Q(10121,10000),Q(7,5),17001),
                          (Q(1,10),Q(10105,10000),Q(3),100000)]:
        assert (1+3*W)*(1+3*W/r)<a**(4*W)
        width=(base+Q(1,T))*a*Q(cell+1,cell)-base
        assert width < (Q(1,40) if base<2 else Q(1,30))
        print("Width majorant, cell group starting at",cell,":",width)
    assert endpoint(100000,14000)[1]-Q(7,5)<Q(1,40)
    # No knowledge of k is required to bound the width, only the proven cap on k/T.
    for m in range(17001):
        l,u=small(m)
        assert 0<u-l<Q(1,30)
    print("Small-weight cell checks:",17001,"example r=1/100:",*small(10000))
    # Check the state enumerator independently on short paths.
    for j in range(1,5):
        assert brute(j,10)==series(j,10)
    for r in map(Q,('1/10','1/4','1/2','3/4')):
        for a,b in [(Q(1,3),r/3),(r/3,Q(1,3))]:
            assert bridge(1,a,b)==a*(1+b)/(1-b)
        m=int(S*r)
        k=last(m,4)
        assert predicate(m,k,4) and not predicate(m,k+1,4)
        print("r",r,"width-4 lower only",Q(k,T),"width-400 rational pair uses J("+str(m)+")")
    assert bridge(1,Q(1),Q(1)) is None
    assert bridge(1,Q(2),Q(3)) is None
    print("All analytic constant checks passed. Width-400 integer selectors are not evaluated.")

def brute(j,n):
    table=defaultdict(int)
    visited={(0,0),(1,0)}
    def walk(x,y,h,k):
        if x==j:table[h,k]+=1
        if h+k==n:return
        for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)):
            p=x+dx,y+dy
            if 1<=p[0]<=j and p not in visited:
                visited.add(p)
                walk(*p,h+abs(dx),k+abs(dy))
                visited.remove(p)
    walk(1,0,1,0)
    return dict(table)

def series(j,n):
    table=defaultdict(int)
    pending={(START,0,0):1}
    # A path of length n has at most n+1 occupied rows.
    for step in range(n+1):
        tmp=defaultdict(int)
        for (state,h,k),cnt in pending.items():
            for v,a,b,m in graph(j)[state]:
                if h+a+k+b>n:continue
                if v==END:table[h+a,k+b]+=cnt*m
                else:tmp[v,h+a,k+b]+=cnt*m
        pending=tmp
    return dict(table)

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Enable assertions")
    if len(sys.argv)==1:verify()
    else:
        assert len(sys.argv)==4 and sys.argv[1]=="--strip"
        r,w=Q(sys.argv[2]),int(sys.argv[3])
        assert 0<r<1 and 1<=w<=W
        m=int(S*r)
        if m<=17000:print(*small(m))
        else:
            k=last(m,w)
            if w==W:print(*endpoint(m,k))
            else:print("lower only",Q(k,T))
