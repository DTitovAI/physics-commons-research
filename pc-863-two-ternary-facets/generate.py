"""Exhaustive face search. Standard Python 3.9+, integer and rational arithmetic."""
from itertools import combinations, chain, product, permutations
from math import gcd, lcm
from functools import lru_cache
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
import json
assert __debug__
def primitive(v):
    g=gcd(*v)
    if not g:return tuple(v)
    if next(i for i in v if i)<0:g=-g
    return tuple(x//g for x in v)
def pivot(r):return next(i for i,x in enumerate(r) if x)
def echelon(rows):
    """Canonical primitive rows over Q."""
    basis={}
    for v in rows:
        r=tuple(v)
        for j,a in sorted(basis.items()):
            if r[j]:r=tuple(x*a[j]-y*r[j] for x,y in zip(r,a))
        if not any(r):continue
        r=primitive(r)
        i=pivot(r)
        for j,a in basis.items():
            if a[i]:basis[j]=primitive([x*r[i]-y*a[i] for x,y in zip(a,r)])
        basis[i]=r
    return tuple(basis[k] for k in sorted(basis))
def null(rows,n):
    r=echelon(rows)
    js=[pivot(x) for x in r]
    scale=lcm(*(x[j] for x,j in zip(r,js)))
    vecs=[]
    for k in range(n):
        if k in js:continue
        w=[0]*n
        w[k]=scale
        for x,j in zip(r,js):w[j]=-x[k]*(scale//x[j])
        vecs.append(primitive(w))
    return tuple(vecs)
def tr(mat):return tuple(zip(*mat))
grid=range(9)
X=[(1,int(x==1),int(x==2),int(y==1),int(y==2)) for x,y in product(range(3),repeat=2)]
def bob_group():
    for p,q in product(permutations(range(3)),repeat=2):
        for t in (0,1):
            yield tuple(3*q[y]+p[x] if t else 3*p[x]+q[y] for x,y in product(range(3),repeat=2))
group=list(bob_group())
assert len(set(group))==72
def mask(S):return sum(1<<j for j in S)
permute=[[mask([p[i] for i in grid if m>>i&1]) for m in range(512)] for p in group]
def canon(rows,P):
    return tuple(sorted(tuple(sorted(P[x] for x in row)) for row in rows))
def classify(rows):return min(canon(rows,P) for P in permute)
def scaled(rows,z):
    den=lcm(*(x.denominator for row in rows for col in row for x in col),
            *(x.denominator for x in z))
    data=[int(x*den) for x in z]+[int(x*den) for r in rows for c in r for x in c]
    d=gcd(*data)
    assert d
    return [int(x*den)//d for x in z],[[[int(x*den)//d for x in c] for c in r] for r in rows]
def insert(rows,z):
    key=classify(tuple(tuple(mask(b for b in grid if not z[b] and not c[b]) for c in r) for r in rows))
    if key not in out:
        zz,rr=scaled(rows,z)
        out[key]=dict(z=zz,r=rr)
def extend(T):
    """Weights expressing all rows of X by an affine frame inside T."""
    for B in combinations(range(len(T)),5):
        A=[X[T[j]] for j in B]
        if len(echelon(A))==5:break
    else:return None
    ext=[]
    for x in X:
        v,=null(tr(A+[x]),6)
        coeff=[0]*len(T)
        for j,h in zip(B,v):coeff[j]=Q(-h,v[5])
        ext.append(coeff)
    return ext
def multiply(A,v):
    return tuple(sum(x*y for x,y in zip(row,v) if x and y) for row in A)
def search(T):
    ext=extend(T)
    if ext is None:return
    n=len(T)
    h=n-5
    D=null(tr([X[b] for b in T]),n)
    assert len(D)==h
    # Subspaces are represented by the canonical row space of their annihilator.
    col=tr(D)
    spaces=set()
    supports=[]
    for k in range(h+1):
        for S in combinations(range(n),k):
            M=[col[j] for j in S]
            if len(echelon(M))!=k:continue
            ann=echelon(null(M,h))
            spaces.add(ann)
            supports.append((S,ann,M))
    families=[{()}]
    for _ in range(4):
        families.append({echelon(x+y) for x in families[-1] for y in spaces})
        if families[-1]==families[-2]:break
    pool=sorted(families[-1],key=lambda a:(-len(a),a))
    assert all(q in pool for q in spaces)
    basis={a:null(a,h) for a in pool}
    @lru_cache(None)
    def solutions(d):
        ans=[]
        for S,ann,M in supports:
            if not S or any(multiply(ann,d)):continue
            v,=null(tr(M+[d]),len(S)+1)
            if any(c*v[-1]>=0 for c in v[:-1]):continue
            r=[0]*n
            for idx,c in zip(S,v):r[idx]=Q(-c,v[-1])
            assert multiply(D,r)==d
            ans.append((mask(S),ann,tuple(r)))
        return ans
    @lru_cache(None)
    def options(d,V):
        assert any(d)
        allowed=[row for row in solutions(d) if all(not any(multiply(row[1],b)) for b in basis[V])]
        good=[]
        for choice in chain.from_iterable(combinations(allowed,k) for k in range(2,len(allowed)+1)):
            inter=(1<<n)-1
            for m,a,r in choice:inter&=m
            if inter:continue
            if echelon(a for item in choice for a in item[1])==V:
                good.append(tuple(x[2] for x in choice))
        return good
    def feasible(V):
        v=basis[V]
        if not v:return False
        if len(v)>1:return True
        u=v[0]
        return bool(options(u,V) or options(tuple(-x for x in u),V))
    viable=[V for V in pool if feasible(V)]
    def tuples(prefix,start,budget):
        if len(prefix)>=2:yield prefix
        for pos in range(start,len(viable)):
            A=viable[pos]
            k=len(basis[A])
            if k>budget:break
            yield from tuples(prefix+(A,),pos,budget-k)
    print('mask',mask(T),'dimensions',Counter(len(basis[a]) for a in viable),flush=True)
    lines=combos=keep=0
    for spaces_tuple in tuples((),0,h+1):
        columns=tuple(u for V in spaces_tuple for u in basis[V])
        k=len(columns)
        line=null(tr(columns),k)
        if len(line)!=1:continue
        weights=line[0]
        ds=[]
        start=0
        for A in spaces_tuple:
            v=basis[A]
            d=multiply(tr(v),weights[start:start+len(v)]) if v else (0,)*h
            start+=len(v)
            if v and not any(d):break
            ds.append(d)
        if len(ds)!=len(spaces_tuple):continue
        assert all(sum(x)==0 for x in zip(*ds))
        lines+=1
        for sign in (1,-1):
            sets=[]
            for d,B in zip(ds,spaces_tuple):
                choices=options(tuple(sign*x for x in d),B)
                if not choices:break
                sets.append(choices)
            if len(sets)!=len(spaces_tuple):continue
            for rows in product(*sets):
                combos+=1
                if n==9:
                    insert(rows,[0]*9)
                    keep+=1
                    continue
                # Each term is extended by the same frame. Only their sums need to be affine.
                t=tuple(tuple(multiply(ext,c) for c in row) for row in rows)
                mins=[list(map(min,zip(*r))) for r in t]
                z=list(map(sum,zip(*mins)))
                if any(z[b]<=0 for b in grid if b not in T):continue
                assert all(not z[b] for b in T)
                rr=[[tuple(x-y for x,y in zip(c,f)) for c in row] for f,row in zip(mins,t)]
                keep+=1
                insert(rr,z)
    print('mask',mask(T),'subspaces',len(pool),'lines',lines,'choices',combos,'valid',keep,'cumulative classes',len(out),flush=True)
out={}
def main():
    for n in range(6,10):
        for T in combinations(grid,n):
            if min(P[mask(T)] for P in permute)==mask(T):search(T)
    results=[out[k] for k in sorted(out)]
    print('reduced, without positivity',len(results))
    print('settings',sorted(Counter(len(r['r']) for r in results).items()))
    print('missing',sorted(Counter(sum(int(z>0) for z in r['z']) for r in results).items()))
    print('largest row',max(len(row) for r in results for row in r['r']))
    Path('atlas.json').write_text(json.dumps(results,separators=(',',':'))+'\n')
if __name__=='__main__':main()
