"""Independent small checks with integer, Gaussian-integer and rational arithmetic."""
from itertools import combinations_with_replacement as records, combinations, product
from collections import Counter, defaultdict
from fractions import Fraction
from math import prod, factorial
from functools import lru_cache

if not __debug__:
    raise RuntimeError('assertions required')

def gram(R):
    return [[sum(z[i].conjugate()*z[j] for z in R) for j in range(8)] for i in range(8)]

def contract(rows):
    """Raw amplitudes in input coordinates with ordered slots. No permanents routine."""
    p={255:1}
    for r in rows:
        q=defaultdict(int)
        for m,a in p.items():
            for j,v in enumerate(r):
                if v and (m>>j)&1:
                    q[m^(1<<j)]+=a*v
        p={m:a for m,a in q.items() if a}
    return p

def output(p,route):
    q=defaultdict(int)
    for m,a in p.items():
        t={(0,)*8:a}
        for j in range(8):
            if not ((m>>j)&1):continue
            v=defaultdict(int)
            for key,b in t.items():
                for i,w in route[j]:
                    k=list(key)
                    k[i]+=1
                    v[tuple(k)]+=b*w
            t=v
        for key,b in t.items():q[key]+=b
    return {key:b for key,b in q.items() if b}

def ring():
    # Use physical circuits with X/2 and Y/sqrt(8) for these integer numerators.
    Y=[]
    for j in range(4):
        for s in [1,-1]:
            r=[0]*8
            k=(j+1)%4
            r[2*j]=r[2*j+1]=1
            r[2*k]=s
            r[2*k+1]=-s
            Y.append(r)
    assert gram(Y)==[[4*int(i==j) for j in range(8)] for i in range(8)]
    for shift in (0,1):
        # Shift one family of physical rails in the device before measuring.
        route=[[(2*(j//2),1),(2*((j//2+shift)%4)+1,(-1)**j)] for j in range(8)]
        X=[[dict(t).get(i,0) for t in route] for i in range(8)]
        assert gram(X)==[[2*int(i==j) for j in range(8)] for i in range(8)]
        counts=Counter()
        rate=Fraction(0)
        total=Fraction(0)
        for h in records(range(8),4):
            p=contract(Y[i] for i in h)
            q=output(p,route)
            f=prod(factorial(m) for m in Counter(h).values())
            norm=sum(a*a*prod(factorial(i) for i in t) for t,a in q.items())
            assert norm==2**4*sum(a*a for a in p.values())
            weight=Fraction(norm,f*8**4*2**8)
            total+=weight
            if not q:counts['zero']+=1
            elif any(any(t[2*i]+t[2*i+1]!=1 for i in range(4)) for t in q):
                counts['leakage']+=1
            elif len(q)==2 and len(set(map(abs,q.values())))==1 and all(a+b==1 for a,b in zip(*q)):
                assert sorted(i//2 for i in h)==list(range(4))
                assert weight==Fraction(1,2048)
                rate+=weight
                counts['GHZ']+=1
            else:
                # Rule out a local-unitary GHZ by a necessary one-qubit test.
                v={tuple(t[2*i+1] for i in range(4)):a for t,a in q.items()}
                def mixed(i):
                    d=sum(a*a*(-1)**b[i] for b,a in v.items())
                    z=sum(a*v.get(b[:i]+(1,)+b[i+1:],0) for b,a in v.items() if b[i]==0)
                    return d==z==0
                if all(mixed(i) for i in range(4)):
                    # A product across a 2+2 cut is also impossible.
                    def factors(i):
                        left=(0,i)
                        right=tuple(j for j in range(4) if j not in left)
                        w={(tuple(b[j] for j in left),tuple(b[j] for j in right)):a for b,a in v.items()}
                        (x,y),a=next(iter(w.items()))
                        index=list(product((0,1),repeat=2))
                        return all(a*w.get((u,vv),0)==w.get((u,y),0)*w.get((x,vv),0)
                                   for u in index for vv in index)
                    assert any(factors(i) for i in [1,2,3]),(q,h)
                counts['failed rank or marginal']+=1
        assert total==Fraction(70,256) and rate==Fraction(1,128)
        assert counts['GHZ']==16 and sum(counts.values())==330
        print('ring, shift',shift,dict(counts),'four-photon sector',total,'success',rate)

def dense():
    # Python complex values are exact here: all parts are integers of size <= 4096.
    h=[[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]]
    Y=[[v for j in range(4) for v in (1,(1j)**k)] for k in range(4)]
    Y.extend([[2*z*(p==j) for z in r for j in (0,1)] for p in (0,1) for r in h])
    assert gram(Y)==[[16*int(i==j) for j in range(8)] for i in range(8)]
    q=contract(Y[:4])
    assert q=={85:-24,170:24}
    w=Fraction(2*24**2,32**4*2**4)
    assert w==Fraction(9,131072)
    print('dense herald',q,'probability',w)


def subsets(n,k):
    return [sum(1<<i for i in s) for s in combinations(range(n),k)]
@lru_cache(None)
def derivative_rank(k):
    # Exact rational column reduction on the degree 5 to degree 4 derivative.
    basis={}
    for m in subsets(8,5):
        vec={m^(1<<i):Fraction(1) for i in range(k) if (m>>i)&1}
        if reduce_columns(vec,basis):
            lead=vec[min(vec)]
            basis[min(vec)]={j:b/lead for j,b in vec.items()}
    return basis
def reduce_columns(v,basis):
    while v and min(v) in basis:
        z=v[min(v)]
        for j,a in basis[min(v)].items():
            v[j]=v.get(j,0)-z*a
            if v[j]==0:del v[j]
    return bool(v)
def row_test():
    # Two distinct preimage targets. The first is mixed on all four pairs.
    tests=[('mixed',{sum(1<<(2*j+i) for j,i in enumerate(bits)):1
                    for bits in product(range(2),repeat=4) if sum(bits)%2==0}),
           ('pure',{85:-1,170:1})]
    for name,target in tests:
        counts=Counter()
        for d in product((0,1,-1),repeat=8):
            k=sum(bool(t) for t in d)
            if not k:continue
            order=sorted(range(8),key=lambda i:d[i]==0)
            r={}
            for m,v in target.items():
                mask=sum(1<<j for j,i in enumerate(order) if (m>>i)&1)
                r[mask]=Fraction(v*prod(d[i] or 1 for i in range(8) if (m>>i)&1))
            if not reduce_columns(r,derivative_rank(k)):
                counts[k]+=1
                assert k in {4,8}
                if k==4:
                    assert name=='mixed'
                    assert all(bool(d[2*j])==bool(d[2*j+1]) for j in range(4))
        assert counts==({4:48,8:128} if name=='mixed' else {8:128})
        print(name,'single-derivative test, admissible rows among 6560 by support',dict(counts))
if __name__=='__main__':
    ring()
    dense()
    row_test()
