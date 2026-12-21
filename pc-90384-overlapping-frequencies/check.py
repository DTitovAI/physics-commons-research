"""Finite algebra only, in Z[sqrt(2),i]. No floating arithmetic."""
from itertools import combinations,product
from collections import Counter
from fractions import Fraction as F

zero=(0,0,0,0)
one=(1,0,0,0)
root=(0,1,0,0)
def add(x,y):
    return tuple(a+b for a,b in zip(x,y))
def conj(x):
    a,b,c,d=x
    return a,b,-c,-d
def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e+2*b*f-c*g-2*d*h,a*f+b*e-c*h-d*g,
            a*g+2*b*h+c*e+2*d*f,a*h+b*g+c*f+d*e)
def corr(x,y,k):
    s=zero
    for n in x:
        if n+k in y:
            s=add(s,mul(x[n],conj(y[n+k])))
    return s
def rows(factors):
    for signs in product((-1,1),repeat=len(factors)):
        t={0:one}
        for sign,(k,shift) in zip(signs,factors):
            p={0:root}
            for offset in (-1,1):
                p[offset*k]=(-sign*offset,0,0,0) if shift else (0,0,sign,0)
            out={}
            for a in t:
                for b in p:
                    out[a+b]=add(out.get(a+b,zero),mul(t[a],p[b]))
            t=out
        yield t
def check(factors,J):
    R=list(rows(factors))
    V=4**len(factors)
    ref=R[0]
    for i,x in enumerate(R):
        assert sorted(x)==list(range(-(J//2),J//2+1))
        assert all(x[k]!=zero and mul(x[k],conj(x[k]))==
                   mul(ref[k],conj(ref[k])) for k in x)
        for j,y in enumerate(R):
            assert corr(x,y,0)==((V,0,0,0) if i==j else zero)
        assert all(corr(x,x,k)==corr(ref,ref,k) for k in range(1,J))
        assert any(i!=j and all(x[-k]==y[k] for k in x) for j,y in enumerate(R))
    var=sum(F(n*n*mul(a,conj(a))[0],V) for n,a in ref.items())
    assert var==F(sum(k*k for k,_ in factors),2)
    print('rows',len(R),'frequencies',J,'variance',var,'Gram, magnitudes, autocorrelations, reflection OK')
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def enumeration():
    allbits=list(product((0,1),repeat=4))
    digits=list(product((-1,0,1),repeat=4))
    kept=[]
    count=0
    for w in combinations(range(1,24),4):
        if sum(w)>=24 or len({dot(v,w) for v in allbits})<16:
            continue
        count+=1
        if 3 not in Counter(dot(v,w) for v in digits).values():
            kept.append(w)
    assert count==61 and kept==[(1,2,5,15),(1,3,5,14)]
    for w,k in zip(kept,[1,9]):
        fiber=[v for v in digits if dot(v,w)==k]
        assert len(fiber)==2
        assert sum(abs(x) for x in fiber[0]+fiber[1])%2
        diff=tuple(abs(a-b) for a,b in zip(*fiber))
        assert sum(1 for v in set(product(*[(-d,d) for d in diff])) if dot(v,w)==0)==2
        print('span test',w,'frequency',k,'two terms',fiber)
    print(count,'distinct subset sum lists,',count-len(kept),'with triple,',len(kept),'phase conflicts')
if __name__=='__main__':
    check([(1,1)],3)
    check([(1,1),(3,1)],9)
    check([(1,0),(3,0),(5,1)],19)
    check([(1,0),(3,0),(7,1)],23)
    check([(1,0),(3,0),(5,1),(15,1)],49)
    enumeration()
