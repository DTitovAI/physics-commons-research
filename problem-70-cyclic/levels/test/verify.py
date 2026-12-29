"""Replay certificate.json independently in eigenvalue coordinates.
No imports from the certificate finder. Python 3.9+ with assertions enabled.
"""
import json
from math import gcd
from itertools import combinations
from pathlib import Path
from collections import Counter

if not __debug__:raise RuntimeError('Run without -O')
I=range(9)
R=range(3)
TESTS=((1,1,0),(1,1,1),(3,1,1),(10,8,1),(4,1,0),(2,1,0),(4,3,1),
       (3,2,0),(3,2,1),(11,7,5),(5,3,1),(5,1,1),(7,4,1),(11,4,3),
       (2,1,1),(4,4,1),(5,2,1),(6,3,2))

def clip(rays,f):
    # A dictionary of primitive decreasing spectra and sets of active rows.
    vals={p:f(p) for p in rays}
    if not vals or min(vals.values())>=0:return rays
    k=1+max(i for rows in rays.values() for i in rows)
    pos=[p for p,d in vals.items() if d>0]
    neg=[p for p,d in vals.items() if d<0]
    new={p:rays[p] for p in pos}
    new.update({p:rays[p]|{k} for p,d in vals.items() if d==0})
    if not pos:return new
    bits={}
    for j,rows in enumerate(rays.values()):
        for i in rows:bits[i]=bits.get(i,0)|(1<<j)
    for x in pos:
        for y in neg:
            both=rays[x]&rays[y]
            if len(both)<7:continue
            mask=-1
            for i in both:mask&=bits[i]
            if bin(mask).count('1')!=2:continue
            raw=tuple(vals[x]*b-vals[y]*a for a,b in zip(x,y))
            d=gcd(*raw)
            z=tuple(v//d for v in raw)
            assert z not in new and f(z)==0
            new[z]=both|{k}
    return new

def start():
    V={tuple(int(i<=j) for i in I):set(I)-{j} for j in I}
    for h in TESTS:
        products=[a*b for a,b in combinations(h,2)]
        co=sorted([a*a for a in h]+products+[-v for v in products])
        V=clip(V,lambda p:sum(a*b for a,b in zip(co,p)))
    return V

def row(p,P,r,stage,m):
    S=[sum(p[j] for j in block) for block in P]
    if stage==0:
        a,b,c=[p[i] for i in P[r if m>=3 else m]]
        if m<=2:return a+c-2*b
        f,g=((5,2),(3,1),(15,8),(2,1),(5,3),(30,19))[m-3]
        return f*(a-c)-g*S[r]
    a,b,c=[p[i] for i in P[0]]
    if m==0:return S[r]-2*(a-c)
    if m==1:return a+c-2*b
    x,y=(1,2) if m%2==0 else (2,1)
    return 12*(a-c)-3*(a-b if m<4 else b-c)-4*S[x]-2*S[y]

def leaf(p,P,r,t):
    op=t[0]
    H=[tuple(p[i] for i in block) for block in P]
    S=[sum(x) for x in H]
    # squared norm condition scaled by 3^2
    def spread(tri):
        return 2*sum((x-y)**2 for x,y in combinations(tri,2))
    if op=='plain':
        assert spread(H[0])<=S[1]*S[2]
        return
    loss={'base':0,'half':2,'quarter':1,'bias':0}[op]
    e=loss*(S[0]-3*H[0][-1])
    # Unit for d, k, ell, q is 1/12. For q an extra factor 2 is kept.
    d=[4*s-e for s in S]
    D=d[r]
    i,j=(r-1)%3,(r-2)%3
    N=min(d[i],d[j])
    assert N>=D>0
    y=[];w=[]
    for h,(a,b,c) in enumerate(H):
        f=(4-loss if h==0 else 8 if op=='bias' else 4)
        X=f*f*spread(H[h])
        cross=d[h-1]*d[h-2]
        if h==0:
            if op=='bias':assert 36*X<=49*cross
            elif op!='base':assert X<=cross
        else:
            assert X<=cross
            if op!='base':assert X<=d[h]**2
        k=f*(2*a-b-c)
        l=f*(a+b-2*c)
        y.append([k+l,2*k,2*l][t[h+1]])   # 2*single
        # w is 120 times the squared two-edge bound.
        w.append((5*k+6*l)**2 if op=='base' and h==r else 30*(k+l)**2)
    if op=='bias':assert 16*y[0]**2<=49*d[1]*d[2]
    # Each edge from a different block. Schur complement at the N pivot.
    b=4*N*D
    assert y[r]<=2*D and max(y[i]**2,y[j]**2)<=b
    assert (b-y[i]**2)*(b-y[j]**2)>=(2*N*y[r]+y[i]*y[j])**2
    # Two from a non-minimal block.
    for h,g in [(i,j),(j,i)]:
        a=120*N*D-w[h]
        assert a>=60*N*y[r] and a*a>=3600*N*D*y[g]**2
    # Two from the minimal block. Complete the square in theta.
    z=t[4]
    for h in (i,j):
        if z==-1:assert 120*D*D-w[r]>=60*D*y[h]
        else:
            assert 0<=z<200
            assert (120*(200+z)*D**2-400*w[r])*(200-z)*N>=120*10000*D*y[h]**2

def visit(V,P,r,stage,tree,stats,prev=-1):
    assert V
    key=tree[0]
    if isinstance(key,int):
        assert prev<key<(6 if stage else 9)
        for sign,child in [(1,tree[1]),(-1,tree[2])]:
            W=clip(V,lambda p:sign*row(p,P,r,stage,key))
            visit(W,P,r,stage,child,stats,key)
        assert len(tree)==3
        return
    assert key in (('plain','quarter','half','bias') if stage else ('base',))
    assert len(tree)==(1 if key=='plain' else 5)
    if key!='plain':assert all(v in R for v in tree[1:4])
    stats[key]+=1
    stats['vertices']+=len(V)
    for p in V:leaf(p,P,r,tree)

def main():
    packet=json.loads(Path(__file__).with_name('certificate.json').read_text())
    data={(tuple(map(tuple,P)),r):(base,cross) for P,r,base,cross in packet}
    assert len(packet)==len(data)
    V=start()
    stats=[Counter(),Counter()]
    total=domains=0
    for a,b in combinations(range(1,9),2):
        block=(0,a,b)
        rest=[v for v in I if v not in block]
        for c,d in combinations(rest[1:],2):
            mid=(rest[0],c,d)
            P=(block,mid,tuple(v for v in rest if v not in mid))
            def tr(p,j):return sum(p[v] for v in P[j])
            for r in R:
                domains+=1
                W=V
                for j in R:
                    if j!=r:W=clip(W,lambda p:tr(p,j)-tr(p,r))
                W=clip(W,lambda p:sum(p)-tr(p,r)-3*sum(p[B[-1]] for B in P))
                if not W:
                    assert (P,r) not in data
                    continue
                total+=len(W)
                for stage,node in enumerate(data.pop((P,r))):
                    visit(W,P,r,stage,node,stats[stage])
    assert not data and domains==840
    print('Input rays, domains, nonempty, root vertices',len(V),domains,len(packet),total)
    for s in stats:print(dict(s))
    print('Exact replay passed')
if __name__=='__main__':main()
