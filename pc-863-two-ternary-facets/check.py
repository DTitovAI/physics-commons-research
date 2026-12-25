"""Check reduced Bell scores and reconstruct labelled and unlabelled lifts. Python 3.9+."""
from itertools import product, permutations, combinations
from collections import Counter
from functools import lru_cache
from math import factorial,prod,gcd,comb
from pathlib import Path
import json,sys
assert __debug__
words=list(product(range(3),repeat=2))
B=[(1,int(x==1),int(x==2),int(y==1),int(y==2)) for x,y in words]
move=[]
for p,q,t in product(permutations(range(3)),permutations(range(3)),range(2)):
    perm=[words.index((p[x],q[y])[::1-2*t]) for x,y in words]
    move.append(tuple(sum(((m>>j)&1)<<i for i,j in enumerate(perm)) for m in range(512)))
assert len(set(move))==72
N=len(B)
full=(1<<N)-1
def act(rows,P):
    return tuple(sorted(tuple(sorted(P[x] for x in row)) for row in rows))
def canon(rows):return min(act(rows,P) for P in move)
def masks(data):
    z=data['z']
    return tuple(tuple(sum(1<<j for j in range(N) if z[j]+c[j]==0) for c in row) for row in data['r'])
def rank_mod(rows,p=1000003):
    # Independent lower bound. The supplied nonzero affine score gives the upper bound.
    E={}
    for v in rows:
        while any(v):
            i=next(i for i,x in enumerate(v) if x)
            if i not in E:
                inv=pow(v[i],-1,p)
                E[i]=[inv*x%p for x in v]
                break
            v=[(x-v[i]*y)%p for x,y in zip(v,E[i])]
    return len(E)
def audit(data):
    z,R=data['z'],data['r']
    assert all(len(c)==N and all(type(x)==int and x>=0 for x in c) for c in [z]+sum(R,[]))
    assert gcd(*z,*(x for row in R for c in row for x in c))==1
    assert all(min(s)==0 for row in R for s in zip(*row))
    def additive(v):
        return all(v[i]==v[3*(i//3)]+v[i%3]-v[0] for i in range(N))
    assert additive([z[j]+sum(row[0][j] for row in R) for j in range(N)])
    assert all(additive([x-y for x,y in zip(c,row[0])]) for row in R for c in row)
    m=masks(data)
    assert all(len(row)>=2 and len(set(row))==len(row) for row in m)
    tight=[]
    for j,b in enumerate(B):
        if z[j]:continue
        lists=[[a for a,mask in enumerate(row) if mask>>j&1] for row in m]
        assert all(lists)
        ref=[v[0] for v in lists]
        def emit(a):
            left=[1]+[int(a[i]==u) for i,row in enumerate(R) for u in range(1,len(row))]
            tight.append([x*y for x in left for y in b])
        emit(ref)
        for i,L in enumerate(lists):
            for u in L[1:]:emit(ref[:i]+[u]+ref[i+1:])
    assert rank_mod(tight)==len(B[0])*(1+sum(len(row)-1 for row in R))-1
    return canon(m)
def transposed(rows):
    # Recover the tight Alice words at each Bob word, then project by Bob setting.
    assert sorted(map(len,rows))==[3,3]
    def entry(i,u):
        return sum(1<<s for s,(x,y) in enumerate(words) if any(
                b[i]==u and (rows[0][x]&rows[1][y])>>j&1 for j,b in enumerate(words)))
    return canon([[entry(i,u) for u in range(3)] for i in range(2)])
def repetitions(seq):return prod(factorial(j) for j in Counter(seq).values())
def size(rows):
    aut=sum(act(rows,P)==rows for P in move)*repetitions(rows)*prod(map(repetitions,rows))
    n=72*repetitions(list(map(len,rows)))*prod(factorial(len(row)) for row in rows)
    assert n%aut==0
    return n//aut
@lru_cache(None)
def expansions(row,k):
    width=len(row)
    out=[]
    for cuts in combinations(range(1,k),width-1):
        ends=(0,)+cuts+(k,)
        out.append(tuple(x for i,x in enumerate(row) for _ in range(ends[i+1]-ends[i])))
    return out
def lift(keys,alph):
    assert alph and min(alph)>=2
    results=set()
    for i in range(len(alph)):
        rows=[(full,)*k for k in alph]
        rows[i]=(full^7,)+(full,)*(alph[i]-1)
        results.add(canon(rows))
    for key in keys:
        if len(key)>len(alph):continue
        T=0
        for x in key[0]:T|=x
        def assign(i,left,base):
            if i==len(key):
                results.add(canon(base+[(T,)*k for k in left]))
                return
            for j,k in enumerate(left):
                if k<len(key[i]) or (j and left[j-1]==k):continue
                for row in expansions(key[i],k):assign(i+1,left[:j]+left[j+1:],base+[row])
        assign(0,sorted(alph),[])
    labels=sum(map(size,results))
    if tuple(alph)==(3,3):
        assert all(transposed(x) in results for x in results)
        results={min(x,transposed(x)) for x in results}
    return len(results),labels
def count_labelled(keys,alph):
    # Second count without enumerating multiplicity patterns in the target.
    # Select distinct settings for ordered rows, and surject onto each row.
    @lru_cache(None)
    def onto(k,r):
        return sum((-1)**j*comb(r,j)*(r-j)**k for j in range(r+1))
    def from_key(K):
        @lru_cache(None)
        def assign(i,remaining):
            if i==len(K):return 1
            return sum(onto(k,len(K[i]))*assign(i+1,remaining[:j]+remaining[j+1:])
                       for j,k in enumerate(remaining) if k>=len(K[i]))
        sym=sum(act(K,P)==K for P in move)*repetitions(K)
        value=72*assign(0,tuple(alph))
        assert value%sym==0
        return value//sym
    return 6*sum(alph)+sum(from_key(K) for K in keys if len(K)<=len(alph))
def main():
    data=json.loads(Path(__file__).with_name('atlas.json').read_text())
    keys=[audit(d) for d in data]
    assert len(keys)==len(set(keys))
    print('unique reduced non-positivity facets checked',len(keys))
    print('setting sizes',sorted(Counter(tuple(sorted(map(len,k))) for k in keys).items()))
    print('one-based IDs with omitted Bob words',[j for j,d in enumerate(data,1) if any(d['z'])])
    examples=[tuple(map(int,sys.argv[1:]))] if len(sys.argv)>1 else [(2,)*i for i in range(2,6)]+[(3,)*i for i in range(2,6)]+[(2,3,4),(4,)*3,(4,)*4,(4,)*5]
    for sizes in examples:
        count,facets=lift(keys,sizes)
        assert facets==count_labelled(keys,sizes)
        print('Alice',sizes,'classes',count,'labelled',facets,flush=True)
if __name__=='__main__':main()
