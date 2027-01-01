"""Exact verification for the 3 by 3 step block. Optional --plain uses direct dot products."""
from itertools import combinations
from collections import defaultdict
from math import gcd
from functools import lru_cache
import sys
def build(w,h):
    W=w+1; H=h+1; N=W*H
    # Order ideals in row-major mask format
    sink=N-1
    stop=(1<<sink)-1
    @lru_cache(None)
    def enabled(mask,s):
        a=[]
        for j in range(min(h,s)+1):
            for i in range(W):
                u=i+j*W
                if (mask>>u)&1:continue
                if j==0 or ((mask>>(u-W))&1):a.append(u)
                break
        return a
    active=[]; rates=[]; filt=[]
    for s in range(h+w+1):
        start=0 if s<=h else sum(((1<<(s-h))-1)<<(j*W) for j in range(H))
        todo=[start]; seen=set(todo)
        for x in todo:
            for z in enabled(x,s):
                if z==sink:continue
                y=x+(1<<z)
                if y not in seen:seen.add(y);todo.append(y)
        active.append(todo)
        # Decreasing sequence, multiplicity = maximum visits on one chain.
        seq=[]
        for r in range(min(H,W),0,-1):
            score={}
            for x in todo[::-1]:
                f=enabled(x,s)
                score[x]=int(len(f)==r)+max([0]+[score[x+(1<<u)] for u in f if u!=sink])
            seq += [r]*score[start]
        rates.append(seq)
        filt.append(0 if s<h or s==h+w else 1<<(s-h+W*h))
    # Killed marked chain. Backward stages store transposed matrices.
    def setup(p):
        edges={};u=0
        for a in p:
            edges[u]=u+(1 if a=='E' else W);u=edges[u]
        edges[u]=None
        def stage(s):
            M={}
            rev=defaultdict(list)
            for x in active[s]:
                f=enabled(x,s)
                for z in f:
                    if z not in edges: continue
                    v=(x,z)
                    dst=[]
                    for k in f:
                        if k==sink:continue
                        y=x+(1<<k)
                        nxt=z
                        if k==z:
                            nxt=edges[z]
                            if nxt not in enabled(y,s):continue
                        dst.append((y,nxt))
                        rev[y,nxt].append(v)
                    M[v]=(len(f),dst)
            if s>h: M={v:(r,rev[v]) for v,(r,dst) in M.items()}
            return M
        return [stage(s) for s in range(h+w+1)]
    def mul(v,M,r):
        out={}
        for k,x in v.items():
            d,L=M[k]
            if d!=r:out[k]=out.get(k,0)+(r-d)*x
            for u in L:out[u]=out.get(u,0)+x
        return {k:x for k,x in out.items() if x}
    def series(D,F,s):
        a,b=D
        for r in rates[s]:
            if not b:return
            assert min(b.values())>0 and all(i>0 for i in a.values())
            yield a,b
            a,b=mul(a,F[0][s],r),mul(b,F[1][s],r)
        assert not b
    def project(Q,bit,back):
        if not bit and not back:return Q
        if back:return {k:v for k,v in Q.items() if k in back}
        return {k:v for k,v in Q.items() if k[0]&bit}
    # Propagate up to the interval with all releases and no deadlines.
    def side(F,left):
        p=(0,0) if left else (stop,sink)
        vv=[({p:1},{p:1})]
        for s in (range(h) if left else range(h+w,h,-1)):
            Z={}
            for v in vv:
                for x in series(v,F,s):
                    b=project(x[1],filt[s] if left else 0,None if left else F[1][s-1])
                    if not b:continue
                    a=project(x[0],filt[s] if left else 0,None if left else F[0][s-1])
                    g=gcd(*a.values(),*b.values())
                    a,b=[{k:y//g for k,y in t.items()} for t in (a,b)]
                    Z[tuple(tuple(sorted(t.items()))for t in (a,b))]=(a,b)
            vv=Z.values()
        return list(vv)
    ref=setup('E'*w+'N'*h)
    def test(p):
        F=[ref,setup(p)]
        A=side(F,True); B=side(F,False)

        assert A and B
        pairs=0
        strict=False
        if '--plain' not in sys.argv:
            # Put the rows of B in separate base-2^width digits.
            width=224
            pad=1<<(width-1)
            mask=pad*((1<<(width*len(B)))-1)//((1<<width)-1)
            bound=max(t for entry in B for z in entry for t in z.values())
            columns=[defaultdict(int),defaultdict(int)]
            for i,v in enumerate(B):
                for k in range(2):
                    for u,t in v[k].items():
                        columns[k][u] += t<<(i*width)
        for a in A:
            for x,y in series(a,F,h):
                pairs+=len(B)
                if '--plain' in sys.argv:
                    for c,d in B:
                        diff=sum(z*x.get(k,0) for k,z in c.items())-sum(z*y.get(k,0) for k,z in d.items())
                        assert diff>=0
                        strict |= diff>0
                else:
                    assert max(sum(x.values()),sum(y.values()))*bound<pad
                    diff=sum(t*columns[0][u] for u,t in x.items())-sum(t*columns[1][u] for u,t in y.items())
                    assert ((mask+diff)&mask)==mask
                    strict |= diff!=0
        assert strict
        print(p,len(A),len(B),pairs,strict,flush=True)
        return pairs
    print('basis lengths',*(len(r) for r in rates))
    return test
# An independent check of the formula for the reference path.
# Monomial (i,j,a,b) denotes t^i z^j exp(-a*t-b*z).
from math import comb, factorial as fac, prod
from fractions import Fraction as Q

def addto(p,k,v):
    p[k]=p.get(k,0)+v
    if not p[k]:del p[k]

def entry(m,h,r,col):
    tail=r>=h-1
    d=m-1+(r==h) if tail else m-1-r
    u=(-1)**r if not tail else 1
    u*=fac(m+h)//fac(d)
    p={}
    if col==h:
        for k in range(d+1 if tail else 1):
            addto(p,(d-k,k,0,0),u*comb(d,k)*(-1)**k)
    else:
        for k in range(d+1 if tail else 1):
            v=u*comb(d,k)*(-1)**k*fac(d-k+col)
            for i in range(d-k+col+1):
                addto(p,(i,k,1,0),-v//fac(i))
                if tail or i==0:
                    addto(p,(0,k+i,0,int(tail)),v//fac(i))
    return p

@lru_cache(None)
def integral(i,j,a,b):
    assert a>0 and a+b>0
    return sum(Q(comb(i,k)*fac(i-k)*fac(j+k),a**(i-k+1)*(a+b)**(j+k+1))
               for k in range(i+1))

def formula(m,h):
    assert m>=h>=1
    layer={():{(0,0,1,-1):1}}
    for r in range(h+1):
        nxt={}
        for c in range(h+1):
            p=entry(m,h,r,c)
            for cols,poly in layer.items():
                if c in cols:continue
                s=(-1)**sum(i>c for i in cols)
                out=nxt.setdefault(tuple(sorted(cols+(c,))),{})
                for (i,j,a,b),x in p.items():
                    for (k,l,f,g),y in poly.items():
                        addto(out,(i+k,j+l,a+f,b+g),s*x*y)
        layer=nxt
    den=fac(h-1)*fac(m+h)**(h+1)*prod(fac(i) for i in range(h-1))
    return sum(v*integral(*k) for k,v in next(iter(layer.values())).items())/den

def clocks(m,h):
    # North first, then top row. Top firing at j<m needs row below
    # to have finished through j+1 before the firing.
    @lru_cache(None)
    def p(x):
        if x[-1]==m:return Q(1)
        live=[i for i in range(h+1) if x[i]<=m and (i==0 or x[i]<x[i-1])]
        v=Q(0)
        for i in live:
            if i==h and x[h-1]<x[h]+2:continue
            v+=p(x[:i]+(x[i]+1,)+x[i+1:])
        return v/len(live)
    return p((0,)*(h+1))

def compare_formulas():
    total=0
    for h in range(1,9):
        for m in range(h,9):
            x=formula(m,h)
            assert x==clocks(m,h),(m,h,x,clocks(m,h))
            if h==m:print("square",m,x)
            total+=1
    print("determinant vs clock fractions",total)


if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable Python assertions')
    w=h=3
    t=build(w,h)
    paths=[''.join('N' if j in p else 'E' for j in range(w+h)) for p in combinations(range(w+h),h)]
    paths.remove('E'*w+'N'*h)
    print('word, prefix vectors, suffix vectors, comparisons, positive witness')
    total=sum(t(p) for p in paths)
    print('all passed',len(paths),total)
    compare_formulas()
